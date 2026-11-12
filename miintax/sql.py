"""Small helpers for generating SQL text."""


def literal(text):
    """A Python string as an SQL string literal."""
    return "'" + str(text).replace("'", "''") + "'"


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
