import sys
import os
import tempfile
import warnings
from pathlib import Path

import pytest

from goatools.obo_parser import GODag
from goatools.go_enrichment import GOEnrichmentStudy
from goatools.associations import read_associations

"""Test Gene Ontology Enrichment Analysis using mutipletest methods in statsmodels."""

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/data/"
MINI_OBO = os.path.join(ROOT, "mini_obo.obo")

__copyright__ = "Copyright (C) 2010-2018, H Tang et al., All rights reserved."


def test_goea_statsmodels(tmp_path):
    """Test GOEA with local multipletest correction methods for statsmodels."""
    log = sys.stdout
    goeaobj = get_goeaobj()
    study_ids = [line.rstrip() for line in open(ROOT + "small_study")]
    prt_if = lambda nt: nt.p_uncorrected < 0.0005
    ## These will specify to use the statsmodels methods
    methods_sm0 = ['holm-sidak', 'simes-hochberg', 'hommel',
                   'fdr_bh', 'fdr_by', 'fdr_tsbh', 'fdr_tsbky']
                   # 'fdr_gbs' generates a zerodivision warning
    # Prepend "sm_" or "statsmodels_" to a method to use that version
    methods_sm1 = ['sm_bonferroni', 'sm_sidak', 'sm_holm']
    methods = methods_sm0 + methods_sm1

    for method in methods:
        log.write("\nSTATSMODELS METHOD: {M}\n".format(M=method))
        goea_results = goeaobj.run_study(study_ids, methods=[method])
        # Make format_string. Examples:
        # "{NS} {p_uncorrected:5.3e} {p_fdr_bh:5.3e} {name} ({study_count} gene(s))\n"
        fmtstr = "".join(["{NS} {p_uncorrected:5.3e} {",
                  "p_{M}:5.3e".format(M=method),
                  "} {name} ({study_count} gene(s))\n"])
        fout_xlsx = tmp_path / "goea_statsmodels_{M}.xlsx".format(M=method)
        fout_tsv = tmp_path / "goea_statsmodels_{M}.tsv".format(M=method)
        goeaobj.prt_txt(log, goea_results, fmtstr, prt_if=prt_if)
        goeaobj.wr_xlsx(str(fout_xlsx), goea_results)
        goeaobj.wr_tsv(str(fout_tsv), goea_results)


@pytest.mark.parametrize("method", ["sm_sidak", "holm-sidak"])
def test_statsmodels_pvalue_one_no_warning(method):
    """p = 1 made statsmodels warn "divide by zero encountered in log1p"."""
    godag = GODag(MINI_OBO, prt=None)
    pop = ["g{N}".format(N=i) for i in range(10)]
    goea = GOEnrichmentStudy(pop, {g: {"GO:0000004"} for g in pop}, godag, log=None)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        results = goea.run_study(pop[:5], methods=[method], prt=None)
    assert results and all(r.p_uncorrected == 1.0 for r in results)


def get_goeaobj(methods=None):
    """Test GOEA with method, fdr."""
    obo_dag = GODag(ROOT + "goslim_generic.obo")
    fin_assc = ROOT + "slim_association"
    assoc = read_associations(fin_assc, 'id2gos', no_top=True)
    popul_ids = [line.rstrip() for line in open(ROOT + "small_population")]
    goeaobj = GOEnrichmentStudy(popul_ids, assoc, obo_dag, methods=methods)
    return goeaobj


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmpdir:
        test_goea_statsmodels(Path(tmpdir))

# Copyright (C) 2010-2018, H Tang et al., All rights reserved.
