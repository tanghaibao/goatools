"""GODag.write_dag() writes one line per GO term, sorted by GO ID.

        python test_write_dag.py
"""

import io

import pytest

from goatools.cli.plot_go_term import main
from goatools.obo_parser import GODag

OBO = """format-version: 1.2

[Term]
id: GO:0000003
name: grandchild
namespace: biological_process
is_a: GO:0000002 ! child

[Term]
id: GO:0000001
name: root
namespace: biological_process

[Term]
id: GO:0000002
name: child
namespace: biological_process
alt_id: GO:0000009
is_a: GO:0000001 ! root
"""

EXPECTED = [
    "GO:0000001\tlevel-00\tdepth-00\troot [biological_process]",
    "GO:0000002\tlevel-01\tdepth-01\tchild [biological_process]",
    "GO:0000003\tlevel-02\tdepth-02\tgrandchild [biological_process]",
]


@pytest.fixture(name="fin_obo")
def _fin_obo(tmp_path):
    fin = tmp_path / "tiny.obo"
    fin.write_text(OBO)
    return str(fin)


def test_write_dag(fin_obo):
    """Terms are sorted by GO ID; a term with an alternate ID is written once."""
    godag = GODag(fin_obo, prt=None)
    assert "GO:0000009" in godag
    out = io.StringIO()
    godag.write_dag(out)
    assert out.getvalue().splitlines() == EXPECTED


def test_plot_go_term_description(fin_obo):
    """`goatools plot_go_term --description` runs."""
    main([fin_obo, "--description"])


if __name__ == "__main__":
    pytest.main([__file__])
