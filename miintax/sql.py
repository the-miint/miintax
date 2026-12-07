"""Small helpers for generating SQL text."""


def literal(text):
    """A Python string as an SQL string literal."""
    return "'" + str(text).replace("'", "''") + "'"


def glob_escape(path):
    """path as a glob that matches only itself: each glob character of a local path
    ('[', '*', '?') becomes a class of itself ('[[]'). A URL is left as it is."""
    path = str(path)
    if "://" in path:
        return path
    return "".join(f"[{c}]" if c in "[*?" else c for c in path)


def path_literal(path):
    """A path as an SQL string literal that DuckDB's file readers, which take a glob,
    read as the one file it names, so 'out[1].tsv' can't read 'out1.tsv' (glob_escape).
    miint's taxdump and GTDB readers don't glob: give them literal()."""
    return literal(glob_escape(path))


def identifier(name):
    """A name as a quoted SQL identifier ("order" and "class" are reserved)."""
    return '"' + name.replace('"', '""') + '"'


def sample(con, query, n=5):
    """Up to n values from the first column of query, comma-separated, for naming the
    rows at fault in an error message. Empty when query returns no rows."""
    return ", ".join(
        str(row[0]) for row in con.execute(f"{query} LIMIT {n}").fetchall()
    )


def duplicates(con, table, column="id"):
    """Up to five values of column that more than one row of table has, NULL aside,
    comma-separated, for an error message. Empty when there are none."""
    return sample(
        con,
        f"SELECT {column} FROM {table} WHERE {column} IS NOT NULL "
        f"GROUP BY {column} HAVING count(*) > 1 ORDER BY 1",
    )
