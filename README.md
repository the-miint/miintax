# miintax

miintax builds the backbone taxonomy of
[Greengenes2](https://ftp.microbio.me/greengenes_release/): a lineage, domain to
species, for each tip of the GG2 placement tree that GTDB or LTP has a record of. It
combines GTDB's genome taxonomy with LTP's type-strain 16S taxonomy, in GTDB's names
wherever GTDB has the taxon. Its output is the input to tax2tree, which decorates the tree with it.

miintax runs on [DuckDB](https://duckdb.org) with the
[duckdb-miint](https://github.com/the-miint/duckdb-miint) extension. It replaces pltax,
the earlier polars implementation, which is in this repository's history at commit
`8340342`. [`DESIGN.md`](DESIGN.md) has the design and the decisions, with
the defects of pltax's that miintax fixes.

## How a tip gets its lineage

- A GTDB genome takes GTDB's lineage.
- An LTP record whose type strain has a genome in GTDB takes that genome's lineage.
- Any other LTP record is matched to GTDB by its name, directly or through NCBI's
  synonyms, from species up. Where GTDB splits a name into pieces (`Bacillota_A`,
  `Bacillota_B`), the record's nearest GTDB genome in the tree decides the piece. A
  record left above the genus of a genus GTDB splits takes the ranks that all of that
  genus's genomes share.
- A tip in an overrides file takes the lineage given there (see below).

Every choice is a deterministic function of the inputs, and the ledger records each
one with its evidence.

## Installing

```bash
git clone https://github.com/the-miint/miintax.git
cd miintax
pip install .                   # Python 3.12 or later
```

miintax needs miint v1.2.0 or later. The first run installs it from miint's release
builds into `~/.cache/miintax/duckdb-extensions`, so it needs the network once.

## Building

```bash
miintax build --gtdb-release 232 --ltp-release LTP_10_2024 \
  --taxdump taxdump.tar.gz --tree placement.rt.nwk --output gg2
```

`--gtdb-release` and `--ltp-release` download a release once into a cache,
`~/.cache/miintax` (`MIINTAX_CACHE_DIR` moves it). Local files work too:
`--gtdb-metadata` (repeatable: GTDB's `bac120_metadata_r232.tsv.gz` and
`ar53_metadata_r232.tsv.gz`, or a directory holding them) and `--ltp LTP_10_2024.csv`.
Without `--taxdump`, the build uses NCBI's current taxdump, downloaded once a day, so
give one to make a build reproducible. `miintax build --help` lists every option.

A build writes:

| File | What it holds |
|---|---|
| `gg2.primary.tsv` | One line per tip with a record: its id, a tab, and its lineage, `d__…; p__…; …; s__…`. tax2tree's input. |
| `gg2.secondary.tsv` | LTP records' lines completed to species from LTP's own names. tax2tree's `--secondary-taxonomy`, which fills in a tip's ranks below the ones its decoration reaches. |
| `gg2.ledger.tsv.gz` | One row for each record the build read, and for each tip only an override gives a lineage: its lines in the two files, and every decision made about it, with its evidence. Its header gives the software's versions, each input's checksum, the invariants, what each column means, and how to read the file. |
| `gg2.duckdb` | Every stage of the build, as tables, for inspection in DuckDB. `--database` moves it; `--database :memory:` keeps none. |

Before it writes anything, a build checks that its output holds these invariants, which
are the checks tax2tree makes of its input:
- I1: each label has exactly one parent, over both files;
- I2: each id appears once per file;
- I3: every id is a tip of the tree;
- I4: no rank is empty above one that is set;
- I6: every name is one tax2tree accepts. None is empty, has whitespace at either end,
  starts with a rank prefix or holds `;`.

If one is violated, the build writes no file, says which, and exits 1. The
violations stay in the database's `invariant_violations` table. `--allow-violations`
writes the files anyway, for measuring a build, never for a release.

## Corrections and overrides

LTP's records are corrected from [`miintax/data/ltp-corrections.ndjson`](miintax/data/ltp-corrections.ndjson):
spelling fixes, renamings and lineage fixes. Each one states the value it expects and
its evidence. A correction LTP no longer matches fails the build. One that NCBI and
GTDB don't confirm is skipped, with a warning. `--ltp-corrections FILE` uses another
file, and an empty file corrects nothing.

`--overrides FILE` gives tips of the tree curated lineages. This is for tips that
neither GTDB nor LTP names well, such as chloroplasts and mitochondria. The file has
one JSON object per line, one line per tip:

```json
{"tip": "TIP1", "lineage": "d__Bacteria; p__Cyanobacteriota; c__Cyanobacteriia; o__Chloroplast", "replaces": null, "evidence": "..."}
```

`replaces` is the line the tip would otherwise have in the primary file, or `null` if
it would have none. So an override fails the build once that line changes, and its
curator looks again. An override may introduce one new name, its deepest. Each name an
override brings into the primary file must be a clade of the tree, holding no tip
with a lineage that lacks the name. The build fails, naming the lines and tips, for any
override that breaks these rules. The ids in the file are one tree's tips, so miintax
ships no overrides.

## Checking and comparing outputs

```bash
miintax check gg2 --tree placement.rt.nwk          # the invariants, for any output
miintax diff old new --details changes.tsv         # what changed between two outputs
```

`check` reads only the two files and the tree, so it works on pltax's output too.
`diff` compares two outputs line by line. Where a side has a database (`old.duckdb`,
`new.duckdb`), it explains each change with that side's provenance. Both commands exit
0 when all is well (every invariant holds, or the outputs are identical), 1 when not,
and 2 when they couldn't tell.

## Development

```bash
conda create -n miintax -c conda-forge python=3.12 pip
conda activate miintax
pip install -e '.[dev]'                              # includes pytest-xdist, which pytest needs
pytest                                               # the unit tests, in parallel
pytest -n 0                                          # the same, serially
MIINTAX_PARITY_DIR=/path/to/miintax-parity pytest    # also the parity tests
ruff check . && ruff format --check .
```

The parity tests compare builds with pltax's reference outputs, which aren't
distributed; without `MIINTAX_PARITY_DIR` they are skipped, saying why.
`MIINT_EXTENSION` names a local miint build to load instead of the released one. That
build must be built for the same DuckDB version as the installed `duckdb` package,
currently 2.0.0. `MIINT_REPOSITORY` and `MIINT_EXTENSION_DIRECTORY` change where miint
is installed from and to.

Work proceeds in milestones, each planned in `DESIGN.md` and built test first.
[`CLAUDE.md`](CLAUDE.md) gives the rules and conventions.
