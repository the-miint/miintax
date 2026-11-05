"""The tree table: how read_newick numbers nodes, and the checks that the bottom-up
nearest-target search relies on."""

import pytest

from miintax.db import connect
from miintax.tree import check_tree, load_tree

TREE_COLUMNS = [
    "node_index",
    "parent_index",
    "name",
    "branch_length",
    "edge_id",
    "is_tip",
]

# ((a,b)x,(c,d)y)r numbered in postorder, as read_newick numbers it.
VALID = [
    (0, 2, "a"),
    (1, 2, "b"),
    (2, 6, "x"),
    (3, 5, "c"),
    (4, 5, "d"),
    (5, 6, "y"),
    (6, None, "r"),
]


def tree_table(con, nodes):
    """Table t with the read_newick schema, from (node_index, parent_index, name).
    Tips are the nodes that no node names as its parent."""
    con.execute(
        """CREATE OR REPLACE TABLE t (node_index BIGINT, parent_index BIGINT,
           name VARCHAR, branch_length DOUBLE, edge_id BIGINT, is_tip BOOLEAN)"""
    )
    parents = {parent for _, parent, _ in nodes if parent is not None}
    con.executemany(
        "INSERT INTO t VALUES (?, ?, ?, 1.0, NULL, ?)",
        [(i, parent, name, i not in parents) for i, parent, name in nodes],
    )


def test_check_tree_accepts_postorder_numbering(con):
    """Children before parents, root last, contiguous indexes: what read_newick gives."""
    tree_table(con, VALID)
    check_tree(con, "t")


def renamed(nodes, index, name):
    return [(i, p, name if i == index else n) for i, p, n in nodes]


@pytest.mark.parametrize(
    "nodes, message",
    [
        (
            # 0, 1, 2, 3, 4, 5, 7: index 6 missing
            [(i if i < 6 else 7, 7 if p == 6 else p, n) for i, p, n in VALID],
            "numbered 0 to 6",
        ),
        (
            # x is node 0, numbered before its children a (1) and b (2)
            [
                (0, 6, "x"),
                (1, 0, "a"),
                (2, 0, "b"),
                (3, 5, "c"),
                (4, 5, "d"),
                (5, 6, "y"),
                (6, None, "r"),
            ],
            "numbered after their parent: 1, 2",
        ),
        (
            [(i, None if i == 2 else p, n) for i, p, n in VALID],
            "2 roots",
        ),
        (
            [(0, 1, "a"), (1, None, "r"), (2, 1, "b")],
            "the root is node 1, not 2",
        ),
        (renamed(VALID, 1, None), "tips without a name: 1"),
        (renamed(VALID, 1, ""), "tips without a name: 1"),
        (renamed(VALID, 1, "a"), "duplicate tip names: a"),
    ],
)
def test_check_tree_rejects(con, nodes, message):
    """The search walks nodes in index order and assumes each node's children came
    first; tips are found by name. Anything else fails, naming the nodes at fault.
    Duplicate tip names are a planned deviation: pltax silently took the first."""
    tree_table(con, nodes)
    with pytest.raises(ValueError, match=message):
        check_tree(con, "t")


@pytest.mark.miint
def test_read_newick_numbers_nodes_in_postorder(miint_extension, tmp_path):
    """Characterizes miint, whose docs don't promise an order: children before parents,
    siblings in Newick order, root last. pltax broke ties by taking the first child,
    so the search in M5 relies on sibling order too."""
    path = tmp_path / "t.nwk"
    path.write_text("((a:1,b:2)x:1,(c:1,d:1)y:2)r;\n")
    with connect(extension=miint_extension) as con:
        got = con.execute(
            "SELECT name, node_index FROM read_newick(?) ORDER BY node_index",
            [str(path)],
        ).fetchall()
    assert got == [("a", 0), ("b", 1), ("x", 2), ("c", 3), ("d", 4), ("y", 5), ("r", 6)]


@pytest.mark.miint
def test_load_tree_creates_a_checked_tree_table(miint_extension, tmp_path):
    """load_tree keeps read_newick's schema, so miint's tree functions apply to it."""
    path = tmp_path / "t.nwk"
    path.write_text("((a:1,b:2)x:1,(c:1,d:1)y:2)r;\n")
    with connect(extension=miint_extension) as con:
        load_tree(con, str(path))
        description = con.execute("SELECT * FROM tree LIMIT 0").description
        assert [d[0] for d in description] == TREE_COLUMNS
        counts = con.execute("SELECT count(*), count(*) FILTER (is_tip) FROM tree")
        assert counts.fetchone() == (7, 4)


@pytest.mark.miint
def test_load_tree_rejects_duplicate_tip_names(miint_extension, tmp_path):
    """A real Newick file with a repeated tip name fails at load, not later."""
    path = tmp_path / "t.nwk"
    path.write_text("((a:1,a:2)x:1,c:1)r;\n")
    with connect(extension=miint_extension) as con:
        with pytest.raises(ValueError, match="duplicate tip names: a"):
            load_tree(con, str(path))


@pytest.mark.miint
def test_load_tree_rejects_an_unnamed_tip(miint_extension, tmp_path):
    """read_newick names an unlabeled tip '' rather than NULL. Such a tip can never be
    matched to a record, so it fails at load."""
    path = tmp_path / "t.nwk"
    path.write_text("((a:1,:1)x:1,c:1)r;\n")
    with connect(extension=miint_extension) as con:
        with pytest.raises(ValueError, match="tips without a name: 1"):
            load_tree(con, str(path))
