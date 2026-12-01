"""Duplicate population IDs must not inflate the population size used by the GOEA.

        python test_goea_pop_duplicates.py
"""

import pytest

from goatools.go_enrichment import GOEnrichmentStudy
from goatools.obo_parser import GODag

OBO = """format-version: 1.2

[Term]
id: GO:0000001
name: root
namespace: biological_process

[Term]
id: GO:0000002
name: child
namespace: biological_process
is_a: GO:0000001 ! root
"""

ROOT, CHILD = "GO:0000001", "GO:0000002"
POP = ["g{N}".format(N=i) for i in range(10)]
ASSOC = {g: {CHILD} if i < 4 else {ROOT} for i, g in enumerate(POP)}
STUDY = ["g0", "g1", "g2"]


@pytest.fixture(name="godag")
def _godag(tmp_path):
    fin = tmp_path / "tiny.obo"
    fin.write_text(OBO)
    return GODag(str(fin), prt=None)


def _child_record(godag, pop):
    obj = GOEnrichmentStudy(
        pop, {g: set(v) for g, v in ASSOC.items()}, godag,
        methods=["bonferroni"], log=None,
    )
    return {r.GO: r for r in obj.run_study(STUDY, prt=None)}[CHILD]


def test_duplicate_population_ids(godag):
    """Listing every population ID twice gives the same table and p-value."""
    expected = _child_record(godag, POP)
    actual = _child_record(godag, POP + POP)
    assert actual.ratio_in_pop == expected.ratio_in_pop == (4, 10)
    assert actual.p_uncorrected == expected.p_uncorrected


if __name__ == "__main__":
    pytest.main([__file__])
