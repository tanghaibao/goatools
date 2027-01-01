#!/usr/bin/env python
# -*- coding: UTF-8 -*-

"""
python %prog study.file population.file gene-association.file

This program returns P-values for functional enrichment in a cluster of
study genes using Fisher's exact test, and corrected for multiple testing
(including Bonferroni, Holm, Sidak, and false discovery rate)
"""

__copyright__ = "Copyright (C) 2010-2019, H Tang et al., All rights reserved."
__author__ = "various"

import sys
import random
import collections as cx
from functools import lru_cache
from typing import Set, Tuple

import numpy as np

import goatools.wr_tbl as RPT

from .anno.update_association import remove_assc_goids, update_association
from .base import logger
from .goea.algorithms import ALGORITHMS, GoeaContext, get_algorithm
from .gosubdag.utils import chk_kwargs
from .godag.prtfncs import GoeaPrintFunctions
from .multiple_testing import Bonferroni, FDR, HolmBonferroni, Methods, Sidak
from .pvalcalc import FisherFactory
from .ratio import get_terms, is_ratio_different
from .rpt.goea_nt_xfrm import MgrNtGOEAs
from .rpt.prtfmt import PrtFmt


class GOEnrichmentRecord(object):
    """Represents one result (from a single GOTerm) in the GOEnrichmentStudy"""

    namespace2NS = cx.OrderedDict(
        [
            ("biological_process", "BP"),
            ("molecular_function", "MF"),
            ("cellular_component", "CC"),
        ]
    )

    # Fields seen in every enrichment result
    _fldsdefprt = [
        "GO",
        "NS",
        "enrichment",
        "name",
        "ratio_in_study",
        "ratio_in_pop",
        "fold_enrichment",
        "p_uncorrected",
        "depth",
        "study_count",
        "study_items",
    ]
    _fldsdeffmt = (
        # GO, NS, enrichment, name, ratio_in_study, ratio_in_pop, fold_enrichment, p_uncorrected, depth, study_count, study_items
        ["%s"] * 3 + ["%-30s"] + ["%d/%d"] * 2 + ["%.2f"] + ["%.3g"] + ["%d"] * 2 + ["%15s"]
    )

    _SENTINEL = object()

    _flds = set(_fldsdefprt).intersection(
        {"study_items", "study_count", "study_n", "pop_items", "pop_count", "pop_n"}
    )

    def __init__(self, goid, **kwargs):
        # Methods seen in current enrichment result
        # pylint: disable=invalid-name
        self.GO = goid
        self.name = "n.a"
        self.NS = "XX"
        self.depth = "n.a"
        self.method_flds = []
        self.kws = kwargs
        # Ex: ratio_in_pop ratio_in_study study_items p_uncorrected pop_items
        for key, val in kwargs.items():
            setattr(self, key, val)
        _stucnt = kwargs.get("ratio_in_study", (0, 0))
        self.study_count = _stucnt[0]
        self.study_n = _stucnt[1]
        _popcnt = kwargs.get("ratio_in_pop", (0, 0))
        self.pop_count = _popcnt[0]
        self.pop_n = _popcnt[1]
        self.enrichment = self._init_enrichment()
        self.goterm = None  # the reference to the GOTerm

    def get_method_name(self):
        """Return name of first method in the method_flds list."""
        return self.method_flds[0].fieldname

    def get_pvalue(self):
        """Returns pval for 1st method, if it exists. Else returns uncorrected pval."""
        if self.method_flds:
            return getattr(self, "p_{m}".format(m=self.get_method_name()))
        return getattr(self, "p_uncorrected")

    def set_corrected_pval(self, nt_method, pvalue):
        """Add object attribute based on method name."""
        self.method_flds.append(nt_method)
        fieldname = "".join(["p_", nt_method.fieldname])
        setattr(self, fieldname, pvalue)

    def __str__(self, indent=False):
        field_data = (
            [getattr(self, f, "n.a.") for f in self._fldsdefprt[:-1]]
            + [getattr(self, "p_{}".format(m.fieldname)) for m in self.method_flds]
            + [
                ", ".join(
                    str(e) for e in sorted(getattr(self, self._fldsdefprt[-1], set()))
                )
            ]
        )
        fldsdeffmt = self._fldsdeffmt
        field_formatter = (
            fldsdeffmt[:-1] + ["%.3g"] * len(self.method_flds) + [fldsdeffmt[-1]]
        )
        self._chk_fields(field_data, field_formatter)

        # default formatting only works for non-"n.a" data; None is also displayed as "n.a."
        for idx, fld in enumerate(field_data):
            if fld == "n.a." or fld is None:
                field_formatter[idx] = "%s"
                if fld is None:
                    field_data[idx] = "n.a."

        # print dots to show the level of the term
        dots = self.get_indent_dots() if indent else ""
        prtdata = "\t".join(a % b for (a, b) in zip(field_formatter, field_data))
        return "".join([dots, prtdata])

    def get_indent_dots(self):
        """Get a string of dots ("....") representing the level of the GO term."""
        return "." * self.goterm.level if self.goterm is not None else ""

    @staticmethod
    def _chk_fields(field_data, field_formatter):
        """Check that expected fields are present."""
        if len(field_data) == len(field_formatter):
            return
        len_dat = len(field_data)
        len_fmt = len(field_formatter)
        msg = [
            "FIELD DATA({d}) != FORMATTER({f})".format(d=len_dat, f=len_fmt),
            "DAT({N}): {D}".format(N=len_dat, D=field_data),
            "FMT({N}): {F}".format(N=len_fmt, F=field_formatter),
        ]
        raise Exception("\n".join(msg))

    def __repr__(self):
        return "GOEnrichmentRecord({GO})".format(GO=self.GO)

    def set_goterm(self, go2obj):
        """Set goterm and copy GOTerm's name and namespace."""
        if self.GO in go2obj:
            goterm = go2obj[self.GO]
            self.goterm = goterm
            self.name = goterm.name
            self.depth = goterm.depth
            namespace = self.goterm.namespace
            self.NS = self.namespace2NS.get(namespace, namespace)

    @property
    def fold_enrichment(self):
        """Ratio of observed to expected representation (study proportion / population proportion).

        Returns the fold enrichment (>1 means enriched, <1 means purified/depleted).
        Returns None if the population proportion cannot be computed.
        """
        if self.study_n == 0 or self.pop_n == 0 or self.pop_count == 0:
            return None
        return (1.0 * self.study_count / self.study_n) / (
            1.0 * self.pop_count / self.pop_n
        )

    def _init_enrichment(self):
        """Mark as 'enriched' or 'purified'."""
        if self.study_n:
            return (
                "e"
                if (
                    (1.0 * self.study_count / self.study_n)
                    > (1.0 * self.pop_count / self.pop_n)
                )
                else "p"
            )
        return "p"

    def update_remaining_fldsdefprt(self, min_ratio=None):
        """Finish updating self (GOEnrichmentRecord) field, is_ratio_different."""
        self.is_ratio_different = is_ratio_different(
            min_ratio, self.study_count, self.study_n, self.pop_count, self.pop_n
        )

    # -------------------------------------------------------------------------------------
    # Methods for getting flat namedtuple values from GOEnrichmentRecord object
    def get_prtflds_default(self):
        """Get default fields."""
        return (
            self._fldsdefprt[:-1]
            + ["p_{M}".format(M=m.fieldname) for m in self.method_flds]
            + [self._fldsdefprt[-1]]
        )

    def get_prtflds_all(self):
        """When converting to a namedtuple, get all possible fields in their original order."""
        flds = []
        dont_add = {"_parents", "method_flds", "relationship_rev", "relationship"}
        # Fields: GO NS enrichment name ratio_in_study ratio_in_pop p_uncorrected
        #         depth study_count p_sm_bonferroni p_fdr_bh study_items
        self._flds_append(flds, self.get_prtflds_default(), dont_add)
        # Fields: GO NS goterm
        #         ratio_in_pop pop_n pop_count pop_items name
        #         ratio_in_study study_n study_count study_items
        #         method_flds enrichment p_uncorrected p_sm_bonferroni p_fdr_bh
        self._flds_append(flds, vars(self).keys(), dont_add)
        # Fields: name level is_obsolete namespace id depth parents children _parents alt_ids
        self._flds_append(flds, vars(self.goterm).keys(), dont_add)
        return flds

    @staticmethod
    def _flds_append(flds, addthese, dont_add):
        """Retain order of fields as we add them once to the list."""
        for fld in addthese:
            if fld not in flds and fld not in dont_add:
                flds.append(fld)

    def get_field_values(self, fldnames, rpt_fmt=True, itemid2name=None):
        """Get flat namedtuple fields for one GOEnrichmentRecord."""
        row = []
        # Loop through each user field desired
        for fld in fldnames:
            # 1. Check the GOEnrichmentRecord's attributes
            val = getattr(self, fld, self._SENTINEL)
            if val is not self._SENTINEL:
                if rpt_fmt:
                    val = self._get_rpt_fmt(fld, val, itemid2name)
                row.append(val)
            else:
                # 2. Check the GO object for the field
                goterm_val = getattr(self.goterm, fld, self._SENTINEL)
                if goterm_val is not self._SENTINEL:
                    val = goterm_val
                    if rpt_fmt:
                        val = self._get_rpt_fmt(fld, val, itemid2name)
                    row.append(val)
                else:
                    # 3. Field not found, raise Exception
                    self._err_fld(fld, fldnames)
            if rpt_fmt:
                assert not isinstance(
                    val, list
                ), "UNEXPECTED LIST: FIELD({F}) VALUE({V}) FMT({P})".format(
                    P=rpt_fmt, F=fld, V=val
                )
        return row

    @staticmethod
    def _get_rpt_fmt(fld, val, itemid2name=None):
        """Return values in a format amenable to printing in a table."""
        if val is None:
            return "n.a."
        if fld.startswith("ratio_"):
            return "{N}/{TOT}".format(N=val[0], TOT=val[1])
        if fld in {"study_items", "pop_items", "alt_ids"}:
            if itemid2name is not None:
                val = [itemid2name.get(v, v) for v in val]
            return ", ".join([str(v) for v in sorted(val)])
        return val

    def _err_fld(self, fld, fldnames):
        """Unrecognized field. Print detailed Failure message."""
        msg = ["ERROR. UNRECOGNIZED FIELD({F})".format(F=fld)]
        actual_flds = set(self.get_prtflds_default() + self.goterm.__dict__.keys())
        bad_flds = set(fldnames).difference(set(actual_flds))
        if bad_flds:
            msg.append("\nGOEA RESULT FIELDS: {}".format(" ".join(self._fldsdefprt)))
            msg.append("GO FIELDS: {}".format(" ".join(self.goterm.__dict__.keys())))
            msg.append(
                "\nFATAL: {N} UNEXPECTED FIELDS({F})\n".format(
                    N=len(bad_flds), F=" ".join(bad_flds)
                )
            )
            msg.append("  {N} User-provided fields:".format(N=len(fldnames)))
            for idx, fldname in enumerate(fldnames, 1):
                mrk = "ERROR -->" if fldname in bad_flds else ""
                msg.append("  {M:>9} {I:>2}) {F}".format(M=mrk, I=idx, F=fldname))
        raise Exception("\n".join(msg))


class GOEnrichmentStudy(object):
    """Runs Fisher's exact test, as well as multiple corrections"""

    objprtres = GoeaPrintFunctions()

    # Keyword args read by GOEnrichmentStudy, FisherFactory and get_algorithm,
    # which also takes args named after an algorithm, e.g. elim_cutoff
    kws_ok: Set[str] = {"name", "log", "alternative", "relationships", "pvalcalc", "algorithm"}

    def __init__(
        self,
        pop,
        assoc,
        obo_dag,
        propagate_counts=True,
        alpha=0.05,
        methods=None,
        **kws
    ):
        # get_algorithm also takes a GoeaAlgorithm class or instance with its own name
        algo_names: Set[str] = set(ALGORITHMS) | {getattr(kws.get("algorithm"), "name", None)} - {None}
        algo_prefixes: Tuple[str, ...] = tuple(name + "_" for name in algo_names)
        chk_kwargs(
            "GOEnrichmentStudy",
            {k: v for k, v in kws.items() if not k.startswith(algo_prefixes)},
            self.kws_ok | {"propagate_counts", "alpha", "methods"},
        )
        self.name = kws.get("name", "")
        self.log = kws["log"] if "log" in kws else sys.stdout
        if self.log:
            self.log.write(
                "\nLoad {NAME} Ontology Enrichment Analysis ...\n".format(
                    NAME=self.name
                )
            )
        self._run_multitest = {
            "local": self._run_multitest_local,
            "statsmodels": self._run_multitest_statsmodels,
        }
        self.pop = set(pop)
        self.pop_n = len(self.pop)
        self.assoc = assoc
        self.obo_dag = obo_dag
        self.alpha = alpha
        if methods is None:
            methods = ["bonferroni", "sidak", "holm"]
        self.methods = Methods(methods)
        # Term-scoring algorithm: 'classic' (default, each term scored
        # independently) or a topology-aware algorithm such as 'elim'
        self.algorithm = get_algorithm(**kws)
        # An algorithm may require a particular Fisher alternative to be
        # meaningful: elim under a two-sided test would let a *depleted* term
        # eliminate its genes from its ancestors, inverting the algorithm.
        _alt = self.algorithm.default_alternative
        if _alt:
            if kws.get("alternative", _alt) != _alt:
                raise ValueError(
                    "THE {A} ALGORITHM REQUIRES alternative={E}; GOT({G})".format(
                        A=self.algorithm.name, E=_alt, G=kws["alternative"]
                    )
                )
            kws = dict(kws, alternative=_alt)
        self.pval_obj = FisherFactory(**kws).pval_obj
        # Ancestor traversal in topology-aware algorithms must use the same
        # relationships that were used to propagate the counts
        self.relationships = kws.get("relationships")
        self.propagate_counts = propagate_counts
        self._warned_precorrected = False

        if propagate_counts:
            update_association(
                assoc, obo_dag, kws.get("relationships"), prt=self.log
            )
        self.go2popitems = get_terms("population", pop, assoc, obo_dag, self.log)

    def _remove_assc_goids(self, assoc, broad_goids):
        """Remove broad GO IDs"""
        ret = remove_assc_goids(assoc, broad_goids)
        logger.info(
            "%d of %d Broad GO IDs remove from association",
            len(ret["goids_removed"]),
            len(broad_goids),
        )
        return ret["assoc_reduced"]

    def run_study(self, study, **kws):
        """Run Gene Ontology Enrichment Study (GOEA) on study ids."""
        study_name = kws.get("name", "current")
        log = self._get_log_or_prt(kws)
        if log:
            log.write(
                "\nRuning {OBJNAME} Ontology Analysis: {STU} study set of {N} IDs.\n".format(
                    OBJNAME=self.name, N=len(study), STU=study_name
                )
            )
        if len(study) == 0:
            return []
        # Key-word arguments:
        methods = Methods(kws["methods"]) if "methods" in kws else self.methods
        alpha = kws["alpha"] if "alpha" in kws else self.alpha
        # Calculate uncorrected pvalues
        results = self.get_pval_uncorr(study, log, kws.get("selected_goids"))
        if not results:
            return []

        if log is not None:
            log.write(
                "  {MSG}\n".format(
                    MSG="\n  ".join(self.get_results_msg(results, study))
                )
            )

        # Do multipletest corrections on uncorrected pvalues and update results
        self._run_multitest_corr(results, methods, alpha, study, log)

        for rec in results:
            # get go term for name and level
            rec.set_goterm(self.obo_dag)

        # 'keep_if' can be used to keep only significant GO terms. Example:
        #     >>> keep_if = lambda nt: nt.p_fdr_bh < 0.05 # if results are significant
        #     >>> goea_results = goeaobj.run_study(geneids_study, keep_if=keep_if)
        if "keep_if" in kws:
            keep_if = kws["keep_if"]
            results = [r for r in results if keep_if(r)]

        # Default sort order:
        results.sort(key=lambda r: [r.enrichment, r.NS, r.p_uncorrected])
        return results  # list of GOEnrichmentRecord objects

    def _get_log_or_prt(self, kws):
        """Allow either keyword, 'log', or 'prt' to be used to suppress or redirect printing"""
        if "log" in kws:
            return kws["log"]
        if "prt" in kws:
            return kws["prt"]
        return self.log

    def run_study_nts(self, study, **kws):
        """Run GOEA on study ids. Return results as a list of namedtuples."""
        goea_results = self.run_study(study, **kws)
        return MgrNtGOEAs(goea_results).get_goea_nts_all()

    def get_results_msg(self, results, study):
        """Return summary for GOEA results."""
        # To convert msg list to string: "\n".join(msg)
        msg = []
        if results:
            fmt = "{M:6,} terms are associated with {N:6,} of {NT:6,}"
            stu_items, num_gos_stu = self.get_item_cnt(results, "study_items")
            pop_items, num_gos_pop = self.get_item_cnt(results, "pop_items")
            stu_txt = fmt.format(N=len(stu_items), M=num_gos_stu, NT=len(set(study)))
            pop_txt = fmt.format(N=len(pop_items), M=num_gos_pop, NT=self.pop_n)
            msg.append("{POP} population items".format(POP=pop_txt))
            msg.append("{STU} study items".format(STU=stu_txt))
        return msg

    def get_pval_uncorr(self, study, log=sys.stdout, selected_goids=None):
        """Calculate the uncorrected pvalues for study items."""
        results = []
        study_in_pop = self.pop.intersection(study)
        # " 99%    378 of    382 study items found in population"
        go2studyitems = get_terms("study", study_in_pop, self.assoc, self.obo_dag, log)
        pop_n, study_n = self.pop_n, len(study_in_pop)
        allterms = set(go2studyitems).union(set(self.go2popitems))
        if selected_goids is not None:
            allterms = allterms.intersection(selected_goids)
        if log is not None:
            self._prt_log_items_found(log, study, study_in_pop, allterms)
        # If no study genes were found in the population, return empty GOEA results
        if not study_in_pop:
            return []

        # Delegate p-value calculation to the term-scoring algorithm. The
        # reported counts below are always the un-eliminated ones, so that a
        # topology-aware algorithm changes the p-values without silently
        # changing what "study_count" and "pop_count" mean. Many terms share a
        # contingency table, so each distinct table is computed once per run.
        algo_res = self._score_terms(
            allterms,
            go2studyitems,
            study_in_pop,
            lru_cache(maxsize=None)(self.pval_obj.calc_pvalue),
            log,
        )
        go2pval, go2flds = algo_res.go2pval, algo_res.go2flds

        for goid in allterms:
            study_items = go2studyitems.get(goid, set())
            study_count = len(study_items)
            pop_items = self.go2popitems.get(goid, set())
            pop_count = len(pop_items)

            one_record = GOEnrichmentRecord(
                goid,
                p_uncorrected=go2pval[goid],
                study_items=study_items,
                pop_items=pop_items,
                ratio_in_study=(study_count, study_n),
                ratio_in_pop=(pop_count, pop_n),
                **go2flds.get(goid, {})
            )

            results.append(one_record)

        return results

    def _score_terms(self, goids, go2studyitems, study_in_pop, calc_pvalue, log):
        """Run the term-scoring algorithm on one study set."""
        return self.algorithm.run(
            GoeaContext(
                goids=goids,
                go2studyitems=go2studyitems,
                go2popitems=self.go2popitems,
                study_ids=study_in_pop,
                study_n=len(study_in_pop),
                pop_n=self.pop_n,
                godag=self.obo_dag,
                relationships=self.relationships,
                propagate_counts=self.propagate_counts,
                calc_pvalue=calc_pvalue,
                log=log,
            )
        )

    def _get_pval_null(self, goids, study_n, num_samples=500):
        """Smallest p-value of each of many random study sets, for FDR.

        Each random set is scored exactly as the study was: same algorithm,
        same Fisher alternative, same GO IDs and same study size. Otherwise
        the observed p-values and the null distribution are not comparable.
        """
        sys.stderr.write(
            "Generate p-value distribution for FDR "
            "based on resampling (this might take a while)\n"
        )
        # The margins never change, so one cache serves every sample
        calc_pvalue = lru_cache(maxsize=None)(self.pval_obj.calc_pvalue)
        pop = list(self.pop)
        distribution = []
        for i in range(num_samples):
            sample = set(random.sample(pop, study_n))
            go2studyitems = get_terms("study", sample, self.assoc, self.obo_dag, None)
            go2pval = self._score_terms(
                goids, go2studyitems, sample, calc_pvalue, None
            ).go2pval
            # go2pval may hold extra terms; the study only reports goids
            smallest_p = min((go2pval[go] for go in goids), default=1.0)
            distribution.append(smallest_p)
            if i % 10 == 0:
                sys.stderr.write(
                    "Sample {0} / {1}: p-value {2}\n".format(i, num_samples, smallest_p)
                )
        return distribution

    def _prt_log_items_found(self, log, study, study_in_pop, allterms):
        """2 GO terms found significant (< 0.05=alpha) (  2 enriched +   0 purified): local bonferroni"""
        # Some study genes may not have been found in the population. Report from orig
        study_n_orig = len(study)
        pop_n, study_n = self.pop_n, len(study_in_pop)
        perc = 100.0 * study_n / study_n_orig if study_n_orig != 0 else 0.0
        log.write(
            "{R:3.0f}% {N:>6,} of {M:>6,} study items found in population({P})\n".format(
                N=study_n, M=study_n_orig, P=pop_n, R=perc
            )
        )
        if study_n:
            log.write(
                "Calculating {N:,} uncorrected p-values using {PFNC}\n".format(
                    N=len(allterms), PFNC=self.pval_obj.name
                )
            )

    def _warn_precorrected(self, usrmethod_flds):
        """Warn once if a correction is stacked on already-dependent p-values."""
        if not self.algorithm.pvals_precorrected or self._warned_precorrected:
            return
        self._warned_precorrected = True
        logger.warning(
            "%s scores each GO term conditioned on its neighbours, so its "
            "p-values are not independent and are usually read as already "
            "accounting for multiple testing. Applying %s on top of them is "
            "likely over-conservative.",
            self.algorithm.name,
            ", ".join(m.fieldname for m in usrmethod_flds),
        )

    def _run_multitest_corr(self, results, usrmethod_flds, alpha, study, log):
        """Do multiple-test corrections on uncorrected pvalues."""
        assert 0 < alpha < 1, "Test-wise alpha must fall between (0, 1)"
        self._warn_precorrected(usrmethod_flds)
        pvals = [r.p_uncorrected for r in results]
        ntobj = cx.namedtuple("ntobj", "results pvals alpha nt_method study")
        for nt_method in usrmethod_flds:
            ntmt = ntobj(results, pvals, alpha, nt_method, study)
            self._run_multitest[nt_method.source](ntmt)
            if log is not None:
                self._log_multitest_corr(log, results, ntmt, alpha)

    def _log_multitest_corr(self, log, results, ntmt, alpha):
        """Print information regarding multitest correction results."""
        ntm = ntmt.nt_method
        attr_mult = "p_{M}".format(M=self.methods.get_fieldname(ntm.source, ntm.method))
        eps = [r for r in results if getattr(r, attr_mult) < alpha]
        sig_cnt = len(eps)
        ctr = cx.Counter([r.enrichment for r in eps])
        log.write("  METHOD {M}:\n".format(M=ntm.method))
        log.write(
            "{N:8,} GO terms found significant (< {A}=alpha) ".format(
                N=sig_cnt, A=alpha
            )
        )
        log.write("({E:3} enriched + {P:3} purified): ".format(E=ctr["e"], P=ctr["p"]))
        log.write("{MSRC} {METHOD}\n".format(MSRC=ntm.source, METHOD=ntm.method))
        log.write(
            "{N:8,} study items associated with significant GO IDs (enriched)\n".format(
                N=len(self.get_study_items(r for r in eps if r.enrichment == "e"))
            )
        )
        log.write(
            "{N:8,} study items associated with significant GO IDs (purified)\n".format(
                N=len(self.get_study_items(r for r in eps if r.enrichment == "p"))
            )
        )

    @staticmethod
    def get_study_items(results):
        """Return a list of study items associated with the given results."""
        study_items = set()
        for obj in results:
            study_items.update(obj.study_items)
        return study_items

    def _run_multitest_statsmodels(self, ntmt):
        """Use multitest mthods that have been implemented in statsmodels."""
        # Only load statsmodels if it is used
        multipletests = self.methods.get_statsmodels_multipletests()
        # Sidak-type methods take log1p(-p); for p = 1 that is -inf, correctly giving 1
        with np.errstate(divide="ignore"):
            results = multipletests(ntmt.pvals, ntmt.alpha, ntmt.nt_method.method)
        pvals_corrected = results[
            1
        ]  # reject_lst, pvals_corrected, alphacSidak, alphacBonf
        self._update_pvalcorr(ntmt, pvals_corrected)

    def _run_multitest_local(self, ntmt):
        """Use multitest mthods that have been implemented locally."""
        corrected_pvals = None
        method = ntmt.nt_method.method
        if method == "bonferroni":
            corrected_pvals = Bonferroni(ntmt.pvals, ntmt.alpha).corrected_pvals
        elif method == "sidak":
            corrected_pvals = Sidak(ntmt.pvals, ntmt.alpha).corrected_pvals
        elif method == "holm":
            corrected_pvals = HolmBonferroni(ntmt.pvals, ntmt.alpha).corrected_pvals
        elif method == "fdr":
            # get the empirical p-value distributions for FDR
            p_val_distribution = self._get_pval_null(
                {r.GO for r in ntmt.results}, ntmt.results[0].study_n
            )
            corrected_pvals = FDR(
                p_val_distribution, ntmt.results, ntmt.alpha
            ).corrected_pvals

        self._update_pvalcorr(ntmt, corrected_pvals)

    @staticmethod
    def _update_pvalcorr(ntmt, corrected_pvals):
        """Add data members to store multiple test corrections."""
        if corrected_pvals is None:
            return
        for rec, val in zip(ntmt.results, corrected_pvals):
            rec.set_corrected_pval(ntmt.nt_method, val)

    def print_results(self, results, min_ratio=None, indent=False, pval=0.05, prt=sys.stdout):
        """Print GOEA results with some additional statistics calculated."""
        self.objprtres.print_results(results, min_ratio=min_ratio, indent=indent, pval=pval, prt=prt)

    # Methods for writing results into tables: text, tab-separated, Excel spreadsheets
    def wr_txt(self, fout_txt, goea_results, prtfmt=None, **kws):
        """Print GOEA results to text file."""
        if not goea_results:
            sys.stdout.write(
                "      0 GOEA results. NOT WRITING {FOUT}\n".format(FOUT=fout_txt)
            )
            return
        with open(fout_txt, "w") as prt:
            if "title" in kws:
                prt.write("{TITLE}\n".format(TITLE=kws["title"]))
            data_nts = self.prt_txt(prt, goea_results, prtfmt, **kws)
            log = self.log if self.log is not None else sys.stdout
            log.write(
                "  {N:>5} GOEA results for {CUR:5} study items. WROTE: {F}\n".format(
                    N=len(data_nts),
                    CUR=len(MgrNtGOEAs(goea_results).get_study_items()),
                    F=fout_txt,
                )
            )

    @staticmethod
    def prt_txt(prt, goea_results, prtfmt=None, **kws):
        """Print GOEA results in text format."""
        objprt = PrtFmt()
        if prtfmt is None:
            flds = [
                "GO",
                "NS",
                "p_uncorrected",
                "ratio_in_study",
                "ratio_in_pop",
                "depth",
                "name",
                "study_items",
            ]
            prtfmt = objprt.get_prtfmt_str(flds)
        prtfmt = objprt.adjust_prtfmt(prtfmt)
        prt_flds = RPT.get_fmtflds(prtfmt)
        data_nts = MgrNtGOEAs(goea_results).get_goea_nts_prt(prt_flds, **kws)
        RPT.prt_txt(prt, data_nts, prtfmt, prt_flds, **kws)
        return data_nts

    def wr_xlsx(self, fout_xlsx, goea_results, **kws):
        """Write a xlsx file."""
        # kws: prt_if indent itemid2name(study_items)
        objprt = PrtFmt()
        prt_flds = kws.get("prt_flds", self.objprtres.get_prtflds_default(goea_results))
        xlsx_data = MgrNtGOEAs(goea_results).get_goea_nts_prt(prt_flds, **kws)
        if "fld2col_widths" not in kws:
            kws["fld2col_widths"] = {
                f: objprt.default_fld2col_widths.get(f, 8) for f in prt_flds
            }
        RPT.wr_xlsx(fout_xlsx, xlsx_data, **kws)

    def wr_tsv(self, fout_tsv, goea_results, **kws):
        """Write tab-separated table data to file"""
        prt_flds = kws.get("prt_flds", self.objprtres.get_prtflds_default(goea_results))
        tsv_data = MgrNtGOEAs(goea_results).get_goea_nts_prt(prt_flds, **kws)
        RPT.wr_tsv(fout_tsv, tsv_data, **kws)

    def prt_tsv(self, prt, goea_results, **kws):
        """Write tab-separated table data"""
        prt_flds = kws.get("prt_flds", self.objprtres.get_prtflds_default(goea_results))
        tsv_data = MgrNtGOEAs(goea_results).get_goea_nts_prt(prt_flds, **kws)
        RPT.prt_tsv(prt, tsv_data, **kws)

    @staticmethod
    def get_ns2nts(results, fldnames=None, **kws):
        """Get namedtuples of GOEA results, split into BP, MF, CC."""
        ns2nts = cx.defaultdict(list)
        nts = MgrNtGOEAs(results).get_goea_nts_all(fldnames, **kws)
        for ntgoea in nts:
            ns2nts[ntgoea.NS].append(ntgoea)
        return ns2nts

    @staticmethod
    def get_item_cnt(results, attrname="study_items"):
        """Get all study or population items (e.g., geneids)."""
        items = set()
        go_cnt = 0
        for rec in results:
            if hasattr(rec, attrname):
                items_cur = getattr(rec, attrname)
                # Only count GO term if there are items in the set.
                if items_cur:
                    items |= items_cur
                    go_cnt += 1
        return items, go_cnt

    def wr_py_goea_results(self, fout_py, goea_results, **kws):
        """Save GOEA results into Python package containing list of namedtuples."""
        var_name = kws.get("var_name", "goea_results")
        docstring = kws.get("docstring", "")
        sortby = kws.get("sortby", None)
        if goea_results:
            from goatools.nt_utils import wr_py_nts

            nts_goea = goea_results
            # If list has GOEnrichmentRecords or verbose namedtuples, exclude some fields.
            if hasattr(goea_results[0], "_fldsdefprt") or hasattr(
                goea_results[0], "goterm"
            ):
                # Exclude some attributes from the namedtuple when saving results
                # to a Python file because the information is redundant or verbose.
                nts_goea = MgrNtGOEAs(goea_results).get_goea_nts_prt(**kws)
            docstring = "\n".join(
                [docstring, "# {VER}\n\n".format(VER=self.obo_dag.version)]
            )
            assert hasattr(nts_goea[0], "_fields")
            if sortby is None:
                sortby = MgrNtGOEAs.dflt_sortby_objgoea
            nts_goea = sorted(nts_goea, key=sortby)
            wr_py_nts(fout_py, nts_goea, docstring, var_name)


# Copyright (C) 2010-2019, H Tang et al., All rights reserved.
