"""The tree table, read from a Newick file by miint's read_newick, and the checks that
the bottom-up nearest-target search relies on."""

import logging

from miintax.sql import literal, sample

log = logging.getLogger(__name__)


def load_tree(con, path):
    """Create table tree (read_newick's schema) from a Newick file, and check it."""
    con.execute(
        "CREATE TABLE tree AS SELECT node_index, parent_index, name, branch_length, "
        f"edge_id, is_tip FROM read_newick({literal(path)})"
    )
    check_tree(con, "tree")
    nodes, tips = con.execute(
        "SELECT count(*), count(*) FILTER (is_tip) FROM tree"
    ).fetchone()
    log.info("tree: %d nodes, %d tips", nodes, tips)


def check_tree(con, table):
    """Raise ValueError unless table's nodes are numbered 0 to n-1, each after its
    children, with one root numbered n-1, and its tips have unique, non-empty names
    (read_newick names an unlabeled tip '', never NULL).

    read_newick numbers nodes in postorder, which satisfies this; miint's
    documentation doesn't promise it."""
    n, low, high, distinct = con.execute(
        f"SELECT count(*), min(node_index), max(node_index), count(DISTINCT node_index) "
        f"FROM {table}"
    ).fetchone()
    if n == 0:
        raise ValueError(f"{table}: no nodes")
    if (low, high, distinct) != (0, n - 1, n):
        raise ValueError(f"{table}: nodes are not numbered 0 to {n - 1}")
    roots = [
        row[0]
        for row in con.execute(
            f"SELECT node_index FROM {table} WHERE parent_index IS NULL ORDER BY 1"
        ).fetchall()
    ]
    if len(roots) != 1:
        listed = ", ".join(str(r) for r in roots[:5])
        raise ValueError(f"{table}: {len(roots)} roots: {listed}")
    if roots[0] != n - 1:
        raise ValueError(f"{table}: the root is node {roots[0]}, not {n - 1}")
    late = sample(
        con,
        f"SELECT node_index FROM {table} WHERE parent_index <= node_index ORDER BY 1",
    )
    if late:
        raise ValueError(f"{table}: nodes numbered after their parent: {late}")
    unnamed = sample(
        con,
        f"SELECT node_index FROM {table} "
        "WHERE is_tip AND (name IS NULL OR name = '') ORDER BY 1",
    )
    if unnamed:
        raise ValueError(f"{table}: tips without a name: {unnamed}")
    duplicated = sample(
        con,
        f"SELECT name FROM {table} WHERE is_tip AND name <> '' "
        "GROUP BY name HAVING count(*) > 1 ORDER BY 1",
    )
    if duplicated:
        raise ValueError(f"{table}: duplicate tip names: {duplicated}")
