#!/usr/bin/env python3
"""Read id2gos annotations to ontologies other than the GO"""

import pytest

from goatools.anno.idtogos_reader import IdToGosReader
from goatools.go_enrichment import GOEnrichmentStudy
from goatools.obo_parser import GODag

OBO = """format-version: 1.2

[Term]
id: {root}
name: root
namespace: other

[Term]
id: {child}
name: child
namespace: other
is_a: {root} ! root
"""


def _read(tmp_path, root, child, bad):
    """Read an ontology and its annotations, with one bad ID per gene"""
    fin_obo = tmp_path / "other.obo"
    fin_obo.write_text(OBO.format(root=root, child=child))
    fin_anno = tmp_path / "id2gos.txt"
    fin_anno.write_text(
        "".join(f"gene{i}\t{child if i < 5 else root};{bad}\n" for i in range(20))
    )
    godag = GODag(str(fin_obo), prt=None)
    return godag, IdToGosReader(str(fin_anno), godag=godag)


@pytest.mark.parametrize(
    "root,child",
    [
        ("HP:0000001", "HP:0000118"),
        ("hsa01100", "hsa04110"),
        ("R-HSA-1640170", "R-HSA-69278"),
    ],
)
def test_other_ontology(tmp_path, root, child):
    """IDs in the ontology are read, whatever their format"""
    godag, annoobj = _read(tmp_path, root, child, "GO:123")
    id2gos = annoobj.get_id2gos()
    assert id2gos == {f"gene{i}": {child if i < 5 else root} for i in range(20)}
    assert annoobj.chk_associations() == 20

    goea = GOEnrichmentStudy(id2gos, id2gos, godag, methods=["bonferroni"], log=None)
    results = {r.GO: r for r in goea.run_study({f"gene{i}" for i in range(5)}, prt=None)}
    assert results[child].ratio_in_study == (5, 5)
    assert results[child].ratio_in_pop == (5, 20)
    assert results[child].p_bonferroni < 0.001
    assert results[root].ratio_in_pop == (20, 20)


def test_no_ontology_loaded(tmp_path):
    """Without an ontology, only a prefix and 7 digits are read"""
    fin_anno = tmp_path / "id2gos.txt"
    fin_anno.write_text("gene1\tHP:0000118;GO:0005575;GO:123;hsa04110\n")
    annoobj = IdToGosReader(str(fin_anno))
    assert annoobj.get_id2gos() == {"gene1": {"HP:0000118", "GO:0005575"}}
    assert annoobj.chk_associations() == 2


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
