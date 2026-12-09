# CLAUDE.md

miintax builds the Greengenes2 backbone taxonomy. It combines GTDB's genome taxonomy with
LTP's type-strain 16S taxonomy, using GTDB names, for the tips of the GG2 placement tree.
Its output goes to tax2tree. It is a port of pltax, the earlier polars implementation, to
DuckDB and duckdb-miint. pltax was removed in M7; it is in the history at `8340342`.

**`DESIGN.md` is the source of truth.** It holds the goals, the milestones and their
status, the defect registry (D1–D16), the data contract, the open questions, and an exact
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
6. Work happens on branch `miintax`. Each milestone, once reviewed and squashed, is
   fast-forwarded into `main`.

During the faithful port (M2–M6), reproduce pltax's behavior, defects included. Mark a
test that pins a defect like `# pltax defect D6: changes in M13`. The exception is the
polyphyletic pass (M5b): there the user chose correctness over parity, and every
difference from pltax is explained (DESIGN.md §3.5).

## Environment and commands

```bash
PY=~/miniconda3/envs/miintax/bin/python          # Python 3.12, duckdb==2.0.0
$PY -m pip install -e '.[dev]'                   # pytest, pytest-xdist, ruff
$PY -m pytest                                    # all but the parity tiers, which skip
$PY -m pytest -n 0                               # the same, serially, for debugging
MIINT_EXTENSION=~/ResearchWork/software/duckdb-miint/build/release/extension/miint/miint.duckdb_extension \
  $PY -m pytest                                  # with a local miint build
~/miniconda3/envs/miintax/bin/ruff check . && ~/miniconda3/envs/miintax/bin/ruff format --check .
# a build on the reference inputs, writing PREFIX.primary.tsv, PREFIX.secondary.tsv,
# PREFIX.ledger.tsv.gz (every record and what was decided about it, with the inputs'
# checksums) and PREFIX.duckdb; put PREFIX outside the repository. Its outputs hold
# every invariant.
M=~/miniconda3/envs/miintax/bin/miintax
$M build \
  --gtdb-metadata ../gtdb-r232 --ltp LTP_10_2024.csv \
  --taxdump ../taxdump.tar.gz --tree ../2026.04.01-placements/placement.rt.nwk \
  --output PREFIX
$M check PREFIX --tree ../2026.04.01-placements/placement.rt.nwk   # the invariant report
$M diff OLD NEW --details changes.tsv          # what changed between two outputs
```

- **`miintax build`** keeps every stage in a DuckDB database, by default
  `<prefix>.duckdb`, for inspection in the DuckDB shell. It refuses a database that
  exists; `--database :memory:` keeps none. `miintax build --help` lists the options,
  including the release shortcuts `--gtdb-release` and `--ltp-release`.
- **Invariants** (DESIGN.md §4.5, M8): a build checks I1–I4 and I6 (I1, I2, I4 and I6
  with miint's `taxonomy_violations`, on its taxonomy tables) and writes no TSV while
  one is violated; the violations stay in the database's `invariant_violations`.
  `--allow-violations` writes the files anyway, for measuring a build, never for a
  release. `miintax check` reads any output's files, pltax's included, with miint's
  `parse_lineage`; `miintax diff` compares two outputs, with each side's provenance
  from `PREFIX.duckdb`. Both exit 0 (holds, or identical), 1 (violated, or different)
  or 2 (couldn't tell).
- **Measuring a fix** (M9–M13): build the previous milestone's commit in a worktree,
  and diff the two outputs (DESIGN.md §5.4). Nothing is stored. Run it from inside
  the worktree, `cd WORKTREE && $PY -m miintax.cli build …`: `python -m` puts the
  current directory ahead of `PYTHONPATH`, so from the main clone it runs the main
  clone's code. Check with `$PY -c 'import miintax; print(miintax.__file__)'`. A
  commit before M11 violates I1 on the reference inputs, so its build needs
  `--allow-violations`.
- **Tests run in parallel** (pytest-xdist, `-n auto --dist loadfile` in
  `pyproject.toml`; without pytest-xdist, pytest stops with "unrecognized arguments").
  One worker per CPU; a file's tests share a worker, so its parity builds (about 4 GB
  each) run one at a time, while different files' builds run at once (about 14 GB in
  all). The unit tier's budget is under 15 s in parallel, raised from 10 s in M15 for now
  (DESIGN.md §5.1).
- **miint is required,** never skipped. Every connection comes from
  `miintax.db.connect`, which loads miint and checks that it has every function miintax
  calls. The miint loaded is the local build that `MIINT_EXTENSION` names, if set.
  Otherwise it is installed from `MIINT_REPOSITORY`, by default miint's unsigned
  release builds at `https://ftp.microbio.me/pub/miint/tagged`.
  - It must be a release no older than `miintax.db.MIINT_MINIMUM` (a local build may
    report a commit hash instead). An older installed miint is replaced with
    `FORCE INSTALL`. A build records the versions it ran with in `build_info`.
  - Every connection keeps extensions in miintax's own directory,
    `MIINT_EXTENSION_DIRECTORY`, by default
    `${XDG_CACHE_HOME:-~/.cache}/miintax/duckdb-extensions`, not DuckDB's shared
    `~/.duckdb`. The first run downloads miint there; `UPDATE EXTENSIONS (miint)`, on
    a connection from `connect()`, fetches a newer release.
  - Without miint, pytest stops before any test, with the reason.
  - When miintax needs general functionality that miint lacks, tell the user. The
    feature request for the miint team is `../miint-feature-request.md`.
- **duckdb is pinned** to the DuckDB version miint is built against. A local miint build
  is stamped with DuckDB's commit hash rather than its version; `miintax.db.connect`
  handles that (DESIGN.md §4.2).
- **pltax** was removed in M7. To run it again, install it into the `pltax` conda env
  from a worktree at `8340342`, the commit the parity reference was made with.
  Importing pltax downloads the NCBI taxdump into `./local-cache` relative to the
  current directory, so never import it from this repository's directory.

## Data

- **Corrections:** `miintax/data/ltp-corrections.ndjson` holds the corrections to LTP's
  records that `build()` applies by default (`--ltp-corrections` names another file):
  spelling fixes, renamings and lineage fixes. Each states the value it expects and
  its evidence, and is checked against the NCBI names and GTDB at every build; one
  that no longer matches LTP fails the build (DESIGN.md M13). A new correction needs
  the same audit.
- **Overrides:** `miintax build --overrides FILE` gives tips of the tree curated
  lineages, such as chloroplasts and mitochondria, one JSON line per tip, each stating
  the lineage it replaces and its evidence, and checked against the taxonomy and the
  tree (DESIGN.md M17). The file is an input, never repository data: its ids are one
  tree's tips.
- **Parity reference:**
  `/Users/dtmcdonald/ResearchWork/2023/2023.07.31-new-gg2-taxonomy/miintax-parity/`
  on when. On teedee, a copy with every input, in the same layout, is in
  `~/dev/miintax-measurement-data/` (2026-12-03); builds for measuring go in its
  `builds/`.
  It holds pltax's outputs, the unstable-id lists, `components/` (pltax's intermediate
  tables) and `manifest.json` (sha256 sums of every input). **Never modify it.** A new
  reference goes in a new directory.
- **Inputs** (GTDB caches, LTP, taxdump, tree) live in the parent directory; the manifest
  gives their exact paths. Don't add data files to this repository; the one exception is
  the corrections in `miintax/data/`. Tests write their
  own small fixture files in `tmp_path`.
  - Parity tests get an input with the `parity_input` fixture, which takes the
    manifest's input name (for example `ltp_csv`).
  - The untracked `LTP_10_2024.csv` in this directory is one of these inputs. Keep it.
- **Raw GTDB r232 files:** `../gtdb-r232/`, with their sums in `SHA256SUMS`. The GTDB
  and type-strain parity tests read them through the `parity_directory` fixture, which
  checks the sums.
- **Release cache:** the release shortcuts cache downloads in `$MIINTAX_CACHE_DIR`, else
  `${XDG_CACHE_HOME:-~/.cache}/miintax`. miint keeps GTDB's files there as served, under
  `gtdb/<release>/`; LTP's are cached as parquet under `ltp/`, with the csv's
  checksum; NCBI's current taxdump, used without `--taxdump`, under
  `ncbi/taxdump-YYYY-MM-DD.tar.gz`, once a day.
- **No network in tests.** Tests point the shortcuts' base URLs at local directories.
  miint downloads a GTDB release only over HTTP(S), so the GTDB tests serve theirs on
  the loopback interface. The one exception is miint itself: the first run installs it
  from its repository, and later runs load it from DuckDB's cache.

## Code conventions

- **Prefer DuckDB.** If something can be done cleanly and easily in DuckDB, do it there,
  not in Python. This covers I/O, including the network (httpfs, `read_json`; no
  urllib or requests), parsing, set operations and checks. Python generates the SQL
  that repeats per rank and runs the stages in order (DESIGN.md §4.8).
- Ranks and tags come only from `miintax.constants`.
- A lineage is a struct of miint's shared schema (`miintax.lineage.LINEAGE_TYPE`): the
  eight rank columns, domain to strain, each name whole (`Bacillota_A`, at species the
  binomial), strain NULL. In code, build one with `lineage_struct`, not a literal, and
  take a base name or suffix from miint's `gtdb_label`/`gtdb_species_label`
  (`lineage.base`, `suffix`, `taxon_value`). A species is written and keyed with its
  lineage's genus; where LTP's binomial names another genus, the passes match both
  forms (`ltp_name_forms`, `lineage.written_species`).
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
- In DuckDB 2.0, `con.sql(...)` raises `ResourceInUseException` while an `execute()`
  result is unfinished, for example right after `execute(...).fetchone()`. Another
  `con.execute(...)` is fine. In miintax code, use `con.execute` throughout.
- `regexp_extract` returns `''`, not NULL, when there is no match or a group doesn't
  take part in the match. pltax (polars) returns NULL in both cases.
- `read_text` returns no row, not an error, for a file that doesn't exist (it takes a
  glob). Count the rows when a missing file must fail.
- DuckDB 2.0 rejects the arrow lambda (`x -> …`). Use `lambda x: …` or a list
  comprehension, `[f.id FOR f IN files]`.
- LTP is cp1252. `read_csv(..., encoding = 'windows-1252')` decodes it exactly as
  pltax did. It needs DuckDB's `encodings` extension, which installs and loads
  automatically. Undefined bytes (0x81, 0x8D, 0x8F, 0x90, 0x9D) raise. With
  `encoding = 'latin-1'`, DuckDB refuses every byte from 0x80 to 0x9F.
- Remote reads are much faster with `SET force_download = true`, which downloads whole
  files instead of making range requests.
- `read_csv(..., comment = '#')` ends a row at a `#` anywhere in it, not only at the
  start of a line (`see #3` reads as `see `). The ledger's writer refuses `#` in a
  field for this reason.
- `read_csv` types a yes/no column BOOLEAN, from as few as 3 rows. A cast in the query,
  as in `SELECT COLUMNS(*)::VARCHAR FROM read_csv(...)`, is pushed into the reader,
  which then reads text: a test that casts doesn't see the types `SELECT *` gives.
