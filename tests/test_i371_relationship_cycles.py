"""Relationships can form cycles, as part_of and has_part do in go.obo (#371)."""

import pytest

from goatools.go_enrichment import GOEnrichmentStudy
from goatools.godag.consts import RELATIONSHIP_SET
from goatools.godag.go_tasks import get_go2ancestors
from goatools.godag.go_tasks import get_go2depth
from goatools.godag.go_tasks import get_go2descendants
from goatools.gosubdag.gosubdag import GoSubDag
from goatools.obo_parser import GODag

ROOT, PATHWAY, ACTIVITY, LEAF = "GO:0008150", "GO:0000002", "GO:0000003", "GO:0000004"

# The activity is part_of the pathway, and the pathway has_part the activity
OBO = """format-version: 1.2

[Term]
id: GO:0008150
name: biological_process
namespace: biological_process

[Term]
id: GO:0000002
name: pathway
namespace: biological_process
is_a: GO:0008150 ! biological_process
relationship: has_part GO:0000003 ! activity

[Term]
id: GO:0000003
name: activity
namespace: biological_process
is_a: GO:0008150 ! biological_process
relationship: part_of GO:0000002 ! pathway

[Term]
id: GO:0000004
name: leaf
namespace: biological_process
is_a: GO:0000003 ! activity
"""

# Terms in a cycle are their own ancestors and descendants
ANCESTORS_ALL = {
    PATHWAY: {ROOT, PATHWAY, ACTIVITY},
    ACTIVITY: {ROOT, PATHWAY, ACTIVITY},
    LEAF: {ROOT, PATHWAY, ACTIVITY},
}
DESCENDANTS_ALL = {
    ROOT: {PATHWAY, ACTIVITY, LEAF},
    PATHWAY: {PATHWAY, ACTIVITY, LEAF},
    ACTIVITY: {PATHWAY, ACTIVITY, LEAF},
}
# Without has_part
ANCESTORS = {PATHWAY: {ROOT}, ACTIVITY: {ROOT, PATHWAY}, LEAF: {ROOT, PATHWAY, ACTIVITY}}
DESCENDANTS = {ROOT: {PATHWAY, ACTIVITY, LEAF}, PATHWAY: {ACTIVITY, LEAF}, ACTIVITY: {LEAF}}
DEPTHS = {ROOT: 0, PATHWAY: 1, ACTIVITY: 2, LEAF: 3}


@pytest.fixture(name="godag")
def _godag(tmp_path):
    fin = tmp_path / "cycle.obo"
    fin.write_text(OBO)
    return GODag(str(fin), optional_attrs={"relationship"}, prt=None)


def _not_empty(go2gos):
    """Terms with no ancestors or descendants are present for some relationships"""
    return {go: gos for go, gos in go2gos.items() if gos}


@pytest.mark.parametrize("relationships", [True, {"part_of", "has_part"}])
def test_cycle(godag, relationships):
    """Ancestors and descendants are found if relationships form a cycle"""
    terms = set(godag.values())
    assert _not_empty(get_go2ancestors(terms, relationships)) == ANCESTORS_ALL
    assert _not_empty(get_go2descendants(terms, relationships)) == DESCENDANTS_ALL


def test_goterm_cycle(godag):
    """The methods of a GO term find the same ancestors and descendants"""
    assert _not_empty({go: o.get_all_upper() for go, o in godag.items()}) == ANCESTORS_ALL
    assert _not_empty({go: o.get_all_lower() for go, o in godag.items()}) == DESCENDANTS_ALL


def test_relationship_set(godag):
    """has_part is not followed if only the relationships in go-basic.obo are specified"""
    terms = set(godag.values())
    assert get_go2ancestors(terms, RELATIONSHIP_SET) == ANCESTORS
    assert get_go2descendants(terms, RELATIONSHIP_SET) == DESCENDANTS


@pytest.mark.parametrize("relationships", [{"part_of"}, {"part_of", "has_part"}, RELATIONSHIP_SET])
def test_depth(godag, relationships):
    """has_part points down, so it is not used for the depth"""
    assert get_go2depth(set(godag.values()), relationships) == DEPTHS


def test_gosubdag(godag):
    """GoSubDag can be created with all relationships"""
    gosubdag = GoSubDag(set(godag), godag, relationships=True, prt=None)
    assert {go: nt.reldepth for go, nt in gosubdag.go2nt.items()} == DEPTHS
    assert {go: nt.dcnt for go, nt in gosubdag.go2nt.items()} == {
        ROOT: 3, PATHWAY: 3, ACTIVITY: 3, LEAF: 0}
    assert _not_empty(gosubdag.rcntobj.go2ancestors) == ANCESTORS_ALL


def test_paths_to_top(godag):
    """A path has each term once"""
    def _paths(goid):
        return {tuple(o.item_id for o in p) for p in godag.paths_to_top(goid, relationships=True)}

    assert _paths(LEAF) == {(ROOT, ACTIVITY, LEAF), (ROOT, PATHWAY, ACTIVITY, LEAF)}
    assert _paths(PATHWAY) == {(ROOT, PATHWAY), (ROOT, ACTIVITY, PATHWAY)}


def _run_goea(godag, algorithm, relationships):
    """Annotate 5 of 20 genes to the leaf term, and use them as the study"""
    assoc = {"g{:02}".format(i): {LEAF if i < 5 else ROOT} for i in range(20)}
    goeaobj = GOEnrichmentStudy(
        set(assoc), assoc, godag, propagate_counts=True, relationships=relationships,
        algorithm=algorithm, methods=["bonferroni"], log=None)
    results = goeaobj.run_study({"g{:02}".format(i) for i in range(5)}, prt=None)
    return {r.GO: r.pop_count for r in results}


@pytest.mark.parametrize("algorithm, relationships", [
    ("classic", True), ("classic", RELATIONSHIP_SET), ("elim", RELATIONSHIP_SET)])
def test_goea(godag, algorithm, relationships):
    """Counts are propagated through a cycle"""
    act = _run_goea(godag, algorithm, relationships)
    assert act == {ROOT: 20, PATHWAY: 5, ACTIVITY: 5, LEAF: 5}


def test_goea_elim_cycle(godag):
    """elim scores a term before its ancestors, which is not possible in a cycle"""
    with pytest.raises(ValueError, match="has_part"):
        _run_goea(godag, "elim", True)


if __name__ == "__main__":
    pytest.main([__file__])
