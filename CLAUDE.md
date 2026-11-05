# CLAUDE.md

miintax builds the Greengenes2 backbone taxonomy. It combines GTDB's genome taxonomy with
LTP's type-strain 16S taxonomy, using GTDB names, for the tips of the GG2 placement tree.
Its output goes to tax2tree. It is a port of pltax (the polars package in `pltax/`) to
DuckDB and duckdb-miint.

**`DESIGN.md` is the source of truth.** It holds the goals, the milestones and their
status, the defect registry (D1–D15), the data contract, the open questions, and an exact
specification of pltax's behavior (Appendix A). Read the relevant sections before starting
any work.

## Absolute rules

- Never `rm`, `git rm`, or otherwise delete anything without explicit permission.
- Never change an expected value in a test without permission. Each fix milestone lists
  the expected values it is allowed to change.
- Fail loudly. Don't skip anything silently. A skipped test tier must say why (pytest
  runs with `-ra`).

## How work proceeds (DESIGN.md §2)

1. Before any work on a milestone, ask its open questions and wait for answers.
2. *Plan: required* milestones get a written plan in DESIGN.md, approved before coding.
3. Red, then green, then refactor. Commit each phase as `M<n> red|green|refactor: …`.
   After each phase, **stop** and summarize: done, verified, problems, deviations, next.
4. Review: run `/code-review` on the milestone diff and handle its findings; then the
   user reviews.
5. Squash the phase commits into `M<n>: <title>`, which also updates the milestone's
   status in DESIGN.md.
6. Work happens on branch `miintax`, which merges into `main` after M7.

During the faithful port (M2–M6), reproduce pltax's behavior, defects included. Mark a
test that pins a defect like `# pltax defect D5: changes in M12`.

## Environment and commands

```bash
PY=~/miniconda3/envs/miintax/bin/python          # Python 3.12, duckdb==2.0.0
$PY -m pip install -e '.[dev]'                   # pytest, ruff
$PY -m pytest                                    # unit tier; miint tests skip with a reason
MIINT_EXTENSION=~/ResearchWork/software/duckdb-miint/build/release/extension/miint/miint.duckdb_extension \
  $PY -m pytest                                  # adds the miint tier
~/miniconda3/envs/miintax/bin/ruff check . && ~/miniconda3/envs/miintax/bin/ruff format --check .
```

- **duckdb is pinned** to the DuckDB version miint is built against. A local miint build
  is stamped with DuckDB's commit hash rather than its version; `miintax.db.connect`
  handles that (DESIGN.md §4.2).
- **pltax itself** runs only in the `pltax` conda env. Importing pltax downloads the NCBI
  taxdump into `./local-cache`, so never import it from this repository directory.
  `pyproject.toml` now describes miintax, so pltax can't be reinstalled from this
  branch. To rebuild it, install from a worktree at `8340342`, the commit the parity
  reference was made with.

## Data

- **Parity reference:**
  `/Users/dtmcdonald/ResearchWork/2023/2023.07.31-new-gg2-taxonomy/miintax-parity/`.
  It holds pltax's outputs, the unstable-id lists, `components/` (pltax's intermediate
  tables) and `manifest.json` (sha256 sums of every input). **Never modify it.** A new
  reference goes in a new directory.
- **Inputs** (GTDB caches, LTP, taxdump, tree) live in the parent directory; the manifest
  gives their exact paths. Don't add data files to this repository.

## Code conventions

- SQL does all set operations. Python generates SQL that repeats per rank and runs the
  stages in order (DESIGN.md §4.8).
- Ranks and tags come only from `miintax.constants`.
- Every test's docstring says what behavior it pins and why it matters.
- Code, comments and docstrings never cite DESIGN.md's section or risk markers
  (`§4.2`, `A.1`, `R2`, …). Say the thing itself. The defect tags above are the one
  exception; each is removed by the milestone that fixes its defect.
- Formatting and linting: ruff, using the configuration in `pyproject.toml`.

## DuckDB notes

- `class` and `order` are reserved words. Quote them in SQL (`"order"`), or use
  `lin['order']` on structs.
- In DuckDB 2.0, relations (`con.sql(...)`) have no `fetchone()`. Use
  `con.execute(...).fetchone()` or `.fetchall()`.
- `regexp_extract` returns `''`, not NULL, when there is no match or a group doesn't
  take part in the match. pltax (polars) returns NULL in both cases.
