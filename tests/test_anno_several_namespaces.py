"""get_id2gos returns the specified branch, even if several namespaces were loaded."""

__copyright__ = "Copyright (C) 2016-present, DV Klopfenstein, H Tang. All rights reserved."

import pytest

from goatools.anno.gaf_reader import GafReader
from goatools.anno.genetogo_reader import Gene2GoReader

# One gene in each branch, one gene in two branches
ANNOS = [
    ("1", "GO:0000001", "BP"),
    ("2", "GO:0000002", "MF"),
    ("3", "GO:0000003", "CC"),
    ("4", "GO:0000001", "BP"),
    ("4", "GO:0000002", "MF"),
]
NS2ID2GOS = {
    "BP": {"1": {"GO:0000001"}, "4": {"GO:0000001"}},
    "MF": {"2": {"GO:0000002"}, "4": {"GO:0000002"}},
    "CC": {"3": {"GO:0000003"}},
}


def _read_gaf(tmp_path, namespaces):
    """Read the annotations from a GAF file"""
    aspect = {"BP": "P", "MF": "F", "CC": "C"}
    lines = ["!gaf-version: 2.1"]
    for gene, goid, nspc in ANNOS:
        lines.append("\t".join([
            "DB", gene, "SYM" + gene, "", goid, "PMID:1", "IDA", "", aspect[nspc],
            "", "", "protein", "taxon:9606", "20260101", "DB", "", ""]))
    fin = tmp_path / "test.gaf"
    fin.write_text("\n".join(lines) + "\n")
    return GafReader(str(fin), namespaces=namespaces)


def _read_gene2go(tmp_path, namespaces):
    """Read the annotations from an NCBI gene2go file"""
    category = {"BP": "Process", "MF": "Function", "CC": "Component"}
    lines = ["#tax_id\tGeneID\tGO_ID\tEvidence\tQualifier\tGO_term\tPubMed\tCategory"]
    for gene, goid, nspc in ANNOS:
        lines.append("\t".join(
            ["9606", gene, goid, "IDA", "-", "name", "1", category[nspc]]))
    fin = tmp_path / "gene2go"
    fin.write_text("\n".join(lines) + "\n")
    return Gene2GoReader(str(fin), taxid=9606, namespaces=namespaces)


def _strkeys(id2gos):
    """NCBI gene IDs are read as integers"""
    return {str(gene): gos for gene, gos in id2gos.items()}


@pytest.mark.parametrize("read", [_read_gaf, _read_gene2go])
@pytest.mark.parametrize("loaded", [None, {"BP", "MF"}, {"BP", "MF", "CC"}])
def test_get_one_of_the_loaded_namespaces(tmp_path, read, loaded):
    """The specified branch is returned, however many were loaded"""
    annoobj = read(tmp_path, loaded)
    for nspc in sorted(loaded or NS2ID2GOS):
        assert _strkeys(annoobj.get_id2gos(nspc)) == NS2ID2GOS[nspc]
        assert _strkeys(annoobj.get_ns2assc()[nspc]) == NS2ID2GOS[nspc]


def test_all_and_not_loaded(tmp_path):
    """'all' returns every loaded branch; a branch that was not loaded is empty"""
    annoobj = _read_gaf(tmp_path, {"BP", "MF"})
    assert annoobj.get_id2gos("all") == {
        "1": {"GO:0000001"},
        "2": {"GO:0000002"},
        "4": {"GO:0000001", "GO:0000002"},
    }
    assert annoobj.get_id2gos("all") == annoobj.get_id2gos_nss()
    assert annoobj.get_id2gos("CC") == {}
