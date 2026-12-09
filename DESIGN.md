# miintax design

Status: approved (2026-11-04). Work happens on branch `miintax`.

## 1. Summary

miintax builds the Greengenes2 (GG2) backbone taxonomy. It combines GTDB's genome taxonomy
with LTP's type-strain 16S taxonomy into one taxonomy that uses GTDB names, covering the tips
of the GG2 placement tree. Its output is the input to tax2tree decoration.

miintax replaces pltax, which is written in polars. The replacement is built on DuckDB and
duckdb-miint ("miint"). tax2tree itself is being implemented natively in miint as separate
work.

### Goals

- **G1 Faithful port.** Reproduce pltax's behavior on DuckDB and miint, and prove it by
  comparing outputs against pltax's (§5.3).
- **G2 Correctness.** Fix the known defects (§3.3). Each fix is a separate change whose
  effect on the output is explained.
- **G3 Determinism and auditability.** Every choice is a deterministic function of the
  inputs. Every record carries its provenance. Ambiguity is recorded, never resolved
  silently.
- **G4 Version independence.** No code is tied to a particular GTDB, LTP or NCBI release.
- **G5 Maintainability.** Small modules, fast tests, explicit data contracts, and a
  CLAUDE.md that lets an agent work in this codebase effectively.
- **G6 Reuse.** Identify the general-purpose pieces and move them into miint (M14).

### Non-goals

- tax2tree, which is going into miint.
- Building the tree or placing sequences (uDance, DEPP, `tree_resolve_placement`).
- SILVA. pltax loads it but never uses it, so it is dropped. Integrating it would be a new
  milestone.
- Naive Bayes classifier training, and release packaging. Mitochondria and chloroplasts
  were a non-goal until M17, which gives them, and any other tips the user curates,
  their lineages through overrides; curating the lists stays outside miintax.
- pltax's command-line interface (`--gtdb-version` etc.). miintax takes explicit inputs
  instead (§4.7).

## 2. Process

### 2.1 Milestone workflow

1. **Interrogation.** Before any work on a milestone, Claude asks its open questions,
   plus any new ones. Work starts only once they are answered.
2. **Plan**, for milestones marked *Plan: required*. The plan is written into the
   milestone's section here and approved before the red phase.
3. **Red.** Write tests that fail, run them, and confirm each fails for the intended
   reason. Commit as `M<n> red: …` (work in progress). **Stop and summarize.**
4. **Green.** Write the minimum code that passes. Commit as `M<n> green: …`.
   **Stop and summarize.**
5. **Refactor.** Clean up while the tests stay green. Commit as `M<n> refactor: …`.
   **Stop and summarize.**
6. **Code review** (Q1, decided). Claude runs `/code-review` on the milestone diff and
   fixes or reports each finding, then the user reviews the diff.
7. **Commit** (Q16, decided). The phase commits are squashed into one milestone commit
   with the subject `M<n>: <title>` and the Co-Authored-By trailer. The same commit
   updates this document: the milestone's status, deviations and measured results.
8. **Merge** (Q15, decided). `main` is fast-forwarded to `miintax` after M7, and from
   M8 on after each milestone is reviewed and squashed. `miintax` stays the working
   branch.

M0 produces no code and has no test phases.

### 2.2 Phase summary format

- **Done:** what changed (files, functions, tests).
- **Verified:** the commands run and their results.
- **Problems:** anything unexpected, including failures that weren't anticipated.
- **Deviations:** every departure from the plan or this document, with the reason.
- **Next:** the next phase.

### 2.3 Rules

These are the user's rules; CLAUDE.md repeats them.

- Never `rm` or otherwise delete without explicit permission.
- Never change an expected test value without permission. Each fix milestone (M9–M13)
  lists the expected values it is allowed to change.
- Fail loudly. Nothing is skipped silently, and a skipped test tier states why.
- The faithful-port milestones (M2–M6) reproduce pltax's behavior, defects included.
  A defect is fixed only in its own milestone (§3.3). Tests that pin a defect say so in
  the form `# pltax defect D6: changes in M13`. The exception is M5b's polyphyletic pass: there the user chose
  correctness over parity (Q18, §3.5), and every difference from pltax is explained.

### 2.4 Priority: stability first

Decided by the user on 2026-11-13, while scoping M9: "I need miintax to get to a point of
stability as a software project, and _then_ we can focus on broad improvement in the
correctness of the scientific result."
- The fix milestones (M9–M13) take the simplest rule the evidence defends, measured on
  what is available. Correctness over parity (Q18) still holds within that bound.
- Deeper questions are recorded as out of scope, for a later correctness phase, rather
  than widening a milestone.

## 3. Background: pltax

pltax was removed from the repository in M7. It is in the history at `8340342`, the
commit the parity reference was made with.

### 3.1 Data flow

```
GTDB bac120 + ar53 metadata ───► GTDB lineages ──► polyphyly table
                                       │                 │
LTP csv ─► LTP lineages ─► exact pass (with NCBI synonyms) ─► polyphyletic pass ─► LTP assignments
NCBI taxdump ─────────────────────┘                     ▲
placement tree ─────────────────────────────────────────┘
LTP assignments + GTDB lineages ─► primary (LTP and GTDB records that are tree tips)
LTP assignments + LTP lineages  ─► secondary (LTP records with gaps filled from LTP's own labels)
primary + secondary ─► tax2tree
```

### 3.2 Algorithm in brief

Appendix A gives the exact semantics.

1. **Parse** each lineage string into seven ranks. Each rank holds a *base* label and an
   optional *suffix*; for GTDB's `Bacillota_A` the base is `Bacillota` and the suffix is
   `A`.
2. **Polyphyly.** A base label is *polyphyletic* at a rank if any GTDB record carries it
   with a suffix.
3. **Exact pass.** From species up to domain, an LTP record whose label is not
   polyphyletic in GTDB takes the full GTDB lineage of a record with that label, cut off
   below the matched rank. If the label doesn't match directly, NCBI synonyms of the same
   taxon are tried.
4. **Polyphyletic pass.** From species up to domain, an unresolved LTP record whose label
   is polyphyletic in GTDB takes the lineage of a nearby GTDB genome in the tree, if that
   genome carries the same base label.
5. **Output.**
   - *Primary*: LTP and GTDB records that are tree tips.
   - *Secondary*: LTP records with gaps. The gaps are filled from LTP's own labels, and a
     record is kept only if it ends up complete through species.

### 3.3 Defect registry

| ID | Defect | Evidence | Fixed in |
|----|--------|----------|----------|
| D1 | The exact pass picks an arbitrary GTDB record for a label that has more than one parent lineage (`.unique`). | GTDB r226: 1,216 species labels, all involving `qc_failed`, whose taxonomy is stale. Example: Agathobacter faecis under p__Bacillota_A vs p__Bacillota. | M10: `qc_failed`, its source, is no longer read. On the reference inputs the two species-level ties left take their type strains, and the deterministic tie-break, recorded in `n_alternatives`, stays for other inputs. |
| D2 | A polyphyletic genus with no GTDB genome in the tree falls back to LTP's own higher-rank label, which can contradict where GTDB places the genus. | rc2: 17 records. Example: Tumebacillus ginsengisoli in f__Alicyclobacillaceae, while GTDB has f__Tumebacillaceae. | M11: the record takes its genus's consensus parent, the ranks all GTDB genomes of the genus share, unless the tree places it elsewhere. On the reference inputs 196 records change; 66 keep the consensus after the type-strain pass |
| D3 | The NCBI synonym path picks arbitrarily among several synonyms that are distinct GTDB taxa. | ref1 vs ref2 differ on 228 records. 222 are *Pseudomonas* records placed in g__Chryseomonas or g__Serpens; 5 flip between Kinneretia and Pelomonas. Each run sends the whole group one way. All 311 ambiguous synonym matches start from a genus GTDB has split, not renamed, and both choices are wrong for most of them: the type strains of 258 of the 304 *Pseudomonas* records are in g__Aquipseudomonas (§3.4). | M9 for records with a type genome. M15 for the rest: the polyphyletic pass's genus check keeps a genus synonym only where the record's nearest genome carries it, takes the one of several the genome carries, and otherwise cuts the match to the ranks above genus they share. On the reference inputs 34 synonym tips are cut (24 of them ambiguous) and one ambiguous synonym kept. In M5b, a genus synonym no longer keeps the tree from placing a record in a piece of its own split genus (§3.5) |
| D4 | The nearest-tip search isn't restricted to the record's label. Targets are every GTDB tip carrying any polyphyletic label at that rank, and the match is dropped afterwards if the labels differ. | Measured in M5b's prototype (§3.5). Restricting the search to the record's label, the intended fix, adds 96 placements, most of them wrong. D4's dropped matches were partly catching D17. | Superseded in M5b: every GTDB genome is searched, and the name and the tree must agree |
| D5 | Nearest-tip selection compares children by the distance below each child and ignores the edge to the child itself, so it isn't the nearest tip. | `cache_nearest_tip` sorts children by their own cached distance. With pltax's targets, miint's search differs from pltax on 61 records, from D5 and ties (§3.5). | M5b (miint's path lengths) |
| D6 | The KF303137 manual correction runs after the species is appended to the lineage, so it deletes the species. | rc2 output: `s__` | M13: the replacement is dropped; LTP 10_2024's lineage has the genus, and KF303137 keeps its species |
| D7 | pltax's `data/*-corrections.ndjson` files (now `miintax/data/`) are never applied, so typos remain. | LTP 10_2024 still has "Yersinia rochesterensi", "Halomonas bachuensi", "Pseudomonas neuropathic". | M13: every record was audited; 14 spelling fixes, 12 renamings and pltax's 2 lineage fixes are applied, each stating the value it expects and checked against NCBI and GTDB at every build. The GTDB file is retired |
| D8 | Non-breaking spaces in LTP names. 60 rows have them; in 2 rows they are UTF-8 bytes read as cp1252, producing `Â`. A non-breaking space inside a name fails the label regex, so the rank becomes NULL. | LTP 10_2024, e.g. OP696622 | M13: each becomes a space, and the species and each rank are trimmed |
| D9 | The secondary file puts LTP labels under GTDB parents that disagree with GTDB naming, so tax2tree sees the same label under two parents. | Consequence of D2, and of LTP filing a label under another parent than GTDB, as Bacillaceae under Caryophanales. M10's reference build: 24 labels. | M11: the line takes GTDB's lineage down to the most specific LTP label GTDB uses, and keeps LTP's names below it; a line that would contradict its primary line is left out. A genus GTDB has only in suffixed pieces takes the one piece the final lineage allows, and otherwise keeps LTP's name (M11's addendum). I1 holds on the reference inputs. M8 detects any violation |
| D10 | The order of rows with equal lineages is arbitrary (unstable sort). | | M6. Sorting by lineage then id is a permitted deviation that changes no content. |
| D11 | GTDB records with only a domain assigned reach the primary file. | rc2: 824 records, from `qc_failed`; 824 in r232 too | M10 (Q12): `qc_failed` isn't read, and records with only a domain are left out of `gtdb_lineage`, so they are neither written nor nearest genomes |
| D12 | Duplicate G-accessions are possible (RS_ and GB_ versions of one assembly, or a genome in both `qc_failed` and the metadata). None observed in rc2. | None in the r232 parity reference: its 1,052,365 GTDB ids are distinct. pltax wrote one primary line per row. | M8: `load_gtdb` and the exact pass refuse a GTDB id with several rows, naming the ids |
| D13 | Code with no effect on output: SILVA, the GenBank organism lookup, each LTP record's NCBI taxid, the SDSD01000000 correction, the placement parquet, GTDB 16S-from-tree, `niceify_gtdb` (rewrites `accession_gtdb`, which nothing reads), stripping `s__` from `qc_failed`'s `ncbi_species`, the taxid casts. | Code reading; confirmed by the reference runs | Dropped in M3 |
| D14 | The synonym path uses the rank string literally. Dumps from before 2025 use `superkingdom`, so domain-level synonyms never match there. | Code reading | M13: `superkingdom` is read as `domain`. No output changes on the reference inputs |
| D15 | The NCBI taxdump is loaded at import time from a cache relative to the current directory. | Created a stray `pltax/local-cache/` on 2026-11-04 | Removed by design (M1) |
| D16 | When a record's species doesn't match, the exact pass falls back to its genus name, assuming the species is still in that genus. Where GTDB has moved the species to another genus and kept the old genus for the rest, the record gets the wrong genus. The result is the same every run, so comparing pltax runs can't reveal it. | GTDB r232 and LTP 10_2024: 241 of 1,470 unambiguous genus-level exact matches, and 23 of 35 unambiguous genus-level synonym matches, disagree with GTDB's classification of the same type strain. Example: Halomonas olivaria, whose type strain GTDB and NCBI both place in *Vreelandella* (§3.4). | M9 for records with a type genome. M15 for the rest: where the record's nearest genome carries another genus, the polyphyletic pass's genus check cuts the fallback to the ranks above genus they share (251 tips on the reference inputs). The passes also match the binomial as LTP writes it, where it names another genus than the lineage, so such a species no longer falls back to the lineage's genus when GTDB has it as written |
| D17 | The polyphyletic pass puts a record into a piece of its own label even where the tree places it with another taxon. Usually GTDB has moved the species to a genus with a different name, so no piece of the record's label is right. | Against type strains (§3.5): 398 of 1,453 checkable pltax placements are wrong, 265 of them because the truth is outside the record's label. In 28% of placements, the record's nearest GTDB genome carries another label, and those are right 16% of the time. | M5b |

### 3.4 Name matching versus type strains

Found on 2026-11-05, during M4, with an exploratory query rather than a test. Inputs:
GTDB r232 (the bac120 and ar53 metadata; `qc_failed` was not checked), LTP 10_2024, and
the 2024-09-13 taxdump.

**What "correct" means here.** LTP records are type strains, and the backbone's goal is
GTDB's taxonomy for them. GTDB classifies genomes. Where GTDB has a genome of the same
type strain, GTDB's lineage for that genome is the answer by definition. Name matching
and synonyms stand in for it.

**The link from an LTP record to its type-strain genome:**
1. the LTP binomial is looked up in `ncbi_names` at rank `species`, any name class,
   giving an NCBI species taxid;
2. GTDB genomes with that `ncbi_species_taxid` and
   `gtdb_type_designation_ncbi_taxa = 'type strain of species'` are its type-strain
   genomes;
3. their `gtdb_taxonomy` is GTDB's classification.

It covers 17,097 of 20,286 LTP records (84%). For 59 of them, the type-strain genomes fall
in more than one GTDB genus.

**The exact pass against it,** for assignments with `n_alternatives = 1` whose
type-strain genomes give one genus:

| Assignment | Compared | Same genus as the type strain |
|---|---|---|
| species, exact | 12,757 | 12,756 |
| species, synonym | 714 | 713 |
| genus, exact | 1,470 | 1,229 (84%) |
| genus, synonym | 35 | 12 (34%) |

- Species-level matching agrees almost perfectly. That shows the link is consistent with
  the names. It isn't independent evidence: both rest on NCBI's taxids and GTDB's type
  designations.
- **The fallback to the genus is where it fails (D16).** In all 241 genus-exact
  disagreements, the type strain's GTDB genus has a different name, not just a suffix.
  The largest groups:
  - Halomonas → Vreelandella (12);
  - Bifidobacterium → Bombiscardovia or Galliscardovia (19);
  - Erythrobacter → Alteraurantiacibacter (10);
  - Lactococcus → Pseudolactococcus (10).

**D3 starts from split genera, not renamed ones.** The 1,354 synonym assignments, by
whether the LTP label exists in GTDB at the matched rank:

| LTP label at that rank | Assignments | Ambiguous |
|---|---|---|
| not in GTDB (renamed) | 1,001 | 1 |
| in GTDB but polyphyletic (split) | 353 | 311 |

- Every ambiguous genus-level synonym match starts from a genus GTDB has split. An NCBI
  synonym of a split genus names just one piece of the split, often a small one.
- ***Pseudomonas*** (304 records):
  - the species don't match, because GTDB r232 places them in other genera
    (*Aquipseudomonas fluorescens*);
  - `Pseudomonas` is polyphyletic (`_M`, `_O`, `_P`, `_S`, `_T`);
  - NCBI taxon 286 lists Chryseomonas and Serpens as synonyms, and GTDB keeps both as
    monophyletic genera.

  The GTDB genus of their type strains: Aquipseudomonas 258; no type-strain genome 31;
  Stutzerimonas 4; Metapseudomonas 3; Chryseomonas 3; Pseudomonas 2; Aquipseudomonas
  and Chryseomonas 1; Halopseudomonas 1; Azomonas 1. None is in Serpens.
- ***Roseateles*** (7 records): NCBI taxon 93681 absorbed Kinneretia, Mitsuaria,
  Paucibacter and Pelomonas. GTDB r232 splits Roseateles into 5 parts and Paucibacter
  into 3, which leaves Kinneretia and Pelomonas as the monophyletic targets. The type
  strains: Paucibacter_A 3, Roseateles 2, Paucibacter 1, Pelomonas 1. None is in
  Kinneretia.
- **Species synonyms are safe and genus synonyms aren't.** A species name is tied to its
  type strain, so a species synonym names the same organism. A genus synonym is a
  judgment about which species the genus contains, and GTDB often disagrees.

**Still to check before relying on it:**
- that each LTP 16S sits next to its type-strain genome in the GG2 tree, the independent
  check (mismatched or contaminated 16S deposits exist);
- the 59 records whose type-strain genomes disagree;
- `qc_failed`'s metadata.

### 3.5 The polyphyletic pass versus type strains

Found on 2026-11-10, in M5b's prototype. It ran in memory on the reference inputs, after
M4's `exact_pass`, with miint's `tree_nearest_tip` on the reference tree. The truth is
GTDB's lineage of each record's type-strain genome, linked as in §3.4. It covers 17,097
records. A record whose type-strain genomes disagree at the rank is skipped.

**pltax's design, on miint's search** (clade scope, pltax's targets, the label checked
afterwards), reproduces pltax's per-rank log within a few records:
- species 859/1,030/795, against pltax's 794;
- genus 1,698/1,714/1,458, against 1,451;
- family 62/508/43, against 44.

61 records differ from pltax, all from D5 and ties.

**How the search is done hardly matters.** When the truth is a piece of the record's own
label, every variant picks the right piece about 88% of the time:

| Variant | Right piece, where the truth is in the label | Truth outside the label |
|---|---|---|
| pltax | 1,055 / 1,188 = 88.8% | 265 |
| clade, no grouping (pltax's design, without D5) | 1,059 / 1,188 = 89.1% | 269 |
| clade, grouped by label (fixes D4 and D5) | 1,052 / 1,199 = 87.7% | 307 |
| path, grouped by label | 1,055 / 1,199 = 88.0% | 307 |
| the nearest GTDB genome, any label | 990 / 1,199 = 82.6% | 254 / 307 right |

**The name–tree conflict is what matters (D17).** In 28% of label-restricted placements
(670 of 2,389), the record's nearest GTDB genome carries another label. Those placements
are right 16% of the time, and the rest are right 88% of the time. Any label-restricted
search must be wrong where the truth is outside the label.

| Design | Placements | Right, of those checkable |
|---|---|---|
| pltax | 2,293 | 1,055 / 1,453 = 72.6% |
| clade search grouped by label | 2,389 | 1,052 / 1,506 = 69.9% |
| **the name and the tree must agree (M5b)** | **1,812** | **1,056 / 1,194 = 88.4%** |
| the tree overrides the name | 2,389 | 1,244 / 1,506 = 82.6% |

- **Agreement** keeps pltax's right answers (1,056 against 1,055) with a third of its
  wrong ones (138 against 398).
- **If the nearest genome carries the record's label,** the label-restricted search finds
  that same genome. So one search over every genome is enough.
- **Mixed clades,** where the clade holds several pieces of the label, are right about
  50% of the time, against 89% for the rest. M5b flags them with `n_alternatives`.
- **Against pltax's final state,** outside *A* (19,971 records):

  | Category | Records |
  |---|---|
  | same | 19,409 |
  | pltax placed the record, and the tree conflicts with the name | 481 |
  | both placed, at different ranks | 71 |
  | both placed at the same rank, in another piece | 10 |

**Genus synonyms against the tree** (M5b's review, 2026-11-10). pltax's rule let any
exact-pass match, synonyms included, keep a record from the polyphyletic pass at that
rank. 26 records had a synonym match at the same rank as a split label of their own
whose piece their nearest genome carries:
- **genus, 24:** Amycolatopsis → Yuhushiella 15, Pseudomonas → Chryseomonas 5,
  Roseateles → Kinneretia 2, Algibacter → Arenitalea 1, Intrasporangium → Monashia 1.
  Of the 11 that can be checked, the synonym is right for none, and the tree for 10.
- **species, 2:** the one that can be checked, *Streptomyces albulus* → *S. noursei*, is
  right by its synonym.

So, decided by the user, a synonym match above species leaves its own rank to the tree,
and still stands where the tree doesn't place the record. Agreement with type strains
becomes 1,066 of 1,205.

**Still to check:** the records without a type-strain genome, which this can only
estimate. The pass matters most for them, once M9 takes type strains first (Q11).

**The genus check (M15).** Since M15 the pass also checks the genus-level name matches
it leaves standing, through a synonym (D3) or the fallback from a species (D16),
against the record's nearest genome. Where that one genome carries another genus, the
record takes the one of its candidate genera the genome carries, or else keeps the
ranks above genus the two share. Ambiguous species matches, a name's two forms that
are both GTDB species, are checked the same way, and an ambiguity the tree can't
settle keeps only what its candidates share (M15 review). On the records with a type
genome, such a contradicted fallback was wrong 179 times in 223, and such a synonym 203
times in 206 (M15 plan). The checks run before the consensus parent, so a cut record of
a split genus takes its genus's consensus where it doesn't conflict with what the tree
kept.

### 3.6 Type strains as evidence

Found on 2026-11-13, in M9's prototype, on the reference inputs. The link is §3.4's.
Each candidate policy started from the tables M8's build keeps. It rebuilt
`ltp_assignment` with miintax's own passes, then ran `build_outputs` and
`write_outputs`, and compared the files with M8's using `miintax diff`'s code. M8's
build violates I1 for 41 labels.

**Which designations.** The LTP binomial links to its species' NCBI taxid, so a genome
designated the type strain of a subspecies, or of a heterotypic synonym, is the type of
another strain.

| Designations used | Records covered | Records gained | Covered records whose shared ranks change |
|---|---|---|---|
| type strain of species | 17,097 | | |
| also of subspecies | 17,110 | 13 | 124 |
| also of heterotypic synonyms | 17,112 | 15 | 34 |

- **Subspecies records.** LTP's 249 non-nominate subspecies records (*Salmonella
  enterica* subsp. *arizonae*) link through their binomial to the species' type strain,
  as M8 matches them by that name.
  - 132 also have a type genome of their own subspecies: NCBI's subspecies taxid is the
    genome's `ncbi_taxid`, designated 'type strain of subspecies'.
  - For 44 of these, GTDB puts that genome in another species, for example
    s__Salmonella arizonae, not s__Salmonella enterica.

**Guards on the link:**
- **Domain:** no record's type genomes are in another domain than its LTP lineage, so a
  domain guard would drop nothing.
- **Two taxids:** 11 binomials give two.
  - In 3, the binomial is a scientific name of one taxon and a synonym of the other.
    Preferring the scientific name gives *Nocardia alni* all seven ranks, where its
    genomes under both taxids agree only through class. It gives *Flavihumibacter
    fluminis* and *Pseudooceanicola antarcticus* their species.
  - In the other 8, the binomial is a synonym in both taxa, and the type genomes it
    reaches agree.
- **Synonym links:** the 839 records linked only through a synonym agree with the tree
  about as well as the rest: at genus 88.7%, against 90.1%.

**Combining a record's type genomes.** With the scientific-name preference, 176 records'
genomes disagree. The first rank where they disagree:

| Rank | phylum | class | order | family | genus | species |
|---|---|---|---|---|---|---|
| Records | 11 | 2 | 7 | 12 | 26 | 118 |

- **At phylum, the disagreements are outliers.**
  - One of *Clostridium perfringens*' three genomes is in Bacteroidota, and one of
    *Melioribacter roseus*' eleven is in Pseudomonadota.
  - 6 records have two genomes in different phyla, for example *Rothia nasimurium*.
- **A majority** (the label more than half hold, rank by rank) keeps more ranks than
  unanimity for 83 records. At the first rank where the genomes disagree, the nearest
  genome carries the majority's label for 37, a minority's for 10, and neither for 31,
  mostly at species.
- **With the extension below, unanimity agrees better.** Where a record's shared type
  ranks stop, its name-and-tree lineage usually continues them. Over the 40 tips whose
  final lineage then differs between the two rules:

  | Rule | Agrees with the tree at genus | at species |
  |---|---|---|
  | unanimous | 33 of 35 (94%) | 10 of 11 |
  | majority | 30 of 39 (77%) | 6 of 37 |

**Where the type strain says less.** Unanimous, with scientific names preferred,
against M8's lineage:

| Outcome | Records | Tips |
|---|---|---|
| the same lineage | 14,055 | 12,008 |
| the type strain is more specific | 2,358 | 2,066 |
| in conflict | 565 | 425 |
| M8 is more specific | 119 | 116 |

- **The conflicts by rank:** phylum 14, class 9, order 47, family 56, genus 340,
  species 99.
- **Where M8 is more specific,** its extra labels are held by one of the record's type
  genomes for 115 of the 119: the name picks among them. For the other 4, no type
  genome holds them.
- **Replacing M8's lineage there** cuts the record, and the secondary fill completes
  it from LTP: I1 rises to 43. **Keeping M8's lineage** where it agrees with every
  rank the type strain has leaves I1 at 25.

**The tree as a check.** At the covered tips, the nearest genome agrees with the type
strain's lineage for 4,659. One of them stops first, without a conflict, for 301. The
first conflicting rank for the rest:

| Rank | phylum | class | order | family | genus | species |
|---|---|---|---|---|---|---|
| Tips | 12 | 5 | 29 | 64 | 1,329 | 8,216 |

- **At genus and species, conflicts are expected:** 16S resolves those ranks poorly.
- **The 46 conflicts at phylum to order sit far from any genome.** Their median
  distance to the nearest genome is 30, against 9 for the other conflicts and 0.9 where
  the two agree.
- **They fall into three groups,** by what the record's name-and-tree lineage (M8's)
  says at the conflicting rank:

  | Group | Records | The name-and-tree lineage | The odd one out |
  |---|---|---|---|
  | (a) | 15 | agrees with the nearest genome | the type genome |
  | (b) | 29 | agrees with the type strain | the record's place in the tree |
  | (c) | 2 | has no label there, or a third one | |

  - **(a):** GTDB classifies the "type genome" as another organism. *Streptomyces
    cinereus*'s is s__Faucicola cinerea, *Pedobacter himalayensis*'s
    s__Enterobacter hormaechei_C, *Actinocorallia glomerata*'s s__Nesterenkonia
    aethiopica. In 8, GTDB's species has the record's epithet in a distant genus
    (*Glycomyces fuscus* → s__Nocardiopsis fusca), which fits a mix-up between species
    sharing an epithet. All 15 link through a scientific name.
  - **(b):** the LTP 16S sits far from every genome (*Thermodesulfobium*, 223), or next
    to a genome of another phylum (*Streptomyces longisporoflavus*, 3.9 from
    *Brevundimonas*). *Filifactor alocis*' own type genome is in the tree, 409 from its
    LTP 16S.
  - **(c):** *Tepidibacillus decaturensis*, whose name-and-tree lineage stops at phylum.
    And *Anaeroarcus burkinensis*, where M8 (Sporomusales, from LTP's family name), the
    type genome (Anaeromusales) and the nearest genome (Propionisporales) all differ.
- **Where a record's own type genome is in the tree** (3,871 covered tips), the LTP 16S
  sits next to it: the median distance is 0.83, and it is the nearest genome for 96%.
- **The same pattern at finer ranks,** the name and the tree agreeing against the type
  strain, occurs at family 3 times, genus 53 and species 98. Some are bad genomes
  (*Actinospica acidiphila*'s is s__Streptomyces althioticus). Others look like GTDB
  transfers that 16S can't resolve (*Bacillus pakistanensis* → *Rossellomorea*).
- **Vetoes:**
  - Leaving the type strain unused wherever the tree conflicts changes 7 fewer lines
    at phylum, and 20 fewer at phylum to order, where I1 becomes 26.
  - Leaving it unused only in group (a), "rule 2", changes 15 records, and I1 stays
    at 25.

**The 16S check.** This tests the link directly.
- **Method:**
  - Each record's LTP 16S, from LTP 10_2024's fasta, is compared with every 16S copy in
    its own type genomes, from GTDB r232's `ssu_all_r232.fna.gz`.
  - The comparison uses miint's `search_sequences_vsearch`: 51,021 pairs in 3.5
    minutes. WFA2's global alignment gives wrong identities for fragments and
    overhangs.
  - GTDB's metadata already holds each genome's own 16S and its best SILVA hit
    (`ssu_silva_*`), a cheaper first look. SILVA's type-strain sequences are LTP's.

| Best identity of a type genome's 16S to the LTP 16S | Records |
|---|---|
| at least 99% | 15,727 |
| 98.65–99% | 312 |
| 94.5–98.65% | 449 |
| 86.5–94.5% | 41 |
| below 86.5% | 31 |
| no comparable 16S | 537 |

- **The link holds** at sequence level for 95% of the comparable records.
- **The type strain's corrections are real.** Under M9's policy, it replaces a
  conflicting name-and-tree lineage for 752 records. 719 can be compared, and for 692
  of them the type genome carries the LTP 16S.
- **Group (a):**
  - For 12 of the 15, the genome's 16S is 71–90% identical to the LTP 16S: the genome
    is another organism, and its own 16S agrees with GTDB's classification of it.
  - 2 are mixed assemblies. The *S. cinereus* genome's 16S is 99.9% identical, and its
    best SILVA hit is AB184072, the LTP record itself; but its marker genes are
    Faucicola. *A. glomerata*'s is 100% identical, with Nesterenkonia markers.
  - 1 is borderline, at 94.9%.
- **Group (b):** 17 of the 24 that can be compared match at 98.65% or more. In the other
  5, GTDB's lineage for the genome agrees with the record's name, and the genome's own
  16S is the odd one.
- **As a rule on its own** ("don't use a type genome whose 16S is below 94.5%"), it
  catches 72 records.
  - It misses the mixed assemblies.
  - 41 of the 72 are genomes whose GTDB lineage agrees with the name, and GTDB's "16S"
    for many of them isn't a 16S. Their best SILVA hits include *Homo sapiens*,
    *Saccharomyces cerevisiae* and flax.
  - It adds about 6 catches at genus or family, where the tree can't help:
    *Actinospica acidiphila* at 89.5%, *Clostridium colicanis* at 92%.
  - It needs two new inputs, LTP's fasta and GTDB's 16S file.

  It is recorded for the later correctness work.
- **Synonym links point at the same strain.** At least 99% identity for 751 of 814
  records linked only through a synonym (92.3%), against 14,976 of 15,746 linked
  through a scientific name (95.1%).
- **Non-nominate subspecies:** the species' type genome's 16S is below 98.65% to the
  record's for 33 of 229 (14%), against 7 of 181 (4%) for nominate subspecies.

**The records without a type genome.** Each choice is scored on the covered records, as
a proxy, by agreement with their type strain.
- **D1:** three exact ties remain. Two are *Symbiobacterium* records, whose tie comes
  from qc_failed's stale class (M10). *Tabrizicola aquatica* has a type genome.
- **D3:** genus-level synonym matches agree with the type strain at genus for 15 of
  220 tips. The nearest genome separates them:

  | The nearest genome | Right | Wrong |
  |---|---|---|
  | carries the synonym's genus | 11 | 2 |
  | carries another genus | 4 | 203 |

  - Cutting a contradicted synonym above genus changes 34 uncovered tips, and I1 stays
    at 25.
  - Falling back to the record's next name match changes the same 34. It takes 7 of
    them into another order, and I1 becomes 26.
- **D16:** the exact genus fallback, at tips:

  | The nearest genome | Agree with the type strain | Conflict |
  |---|---|---|
  | carries the genus | 619 | 24 |
  | carries another genus | 57 | 181 |

  The same rule on the uncovered records would cut 260 tips above genus, and I1 would
  rise from 25 to 77.
- **The secondary file puts the genus back.** Cutting a genus match removes it from the
  primary file only. The secondary file completes the record from LTP's own names, so
  it writes LTP's genus again: for 243 of the 248 uncovered D16 tips.
  - AF212206, *Halomonas axialensis*: the primary line stops at f__Halomonadaceae, and
    the secondary line still says g__Halomonas. Its nearest genome is in
    *Vreelandella*.
  - AB021378, *Pseudomonas ficuserectae* (D3): M8's g__Chryseomonas becomes
    g__Pseudomonas in the secondary file. Its nearest genome is in *Aquipseudomonas*.
  - AY228462, *Alkalihalobacillus algicola*, falls back to class. The fill rebuilds
    `o__Caryophanales; f__Bacillaceae; g__Alkalihalobacillus`, a second family for a
    genus GTDB puts in f__Bacillaceae_D. That is where the I1 cost comes from (D9).

  So for the records without a type genome, the question is what the secondary file
  should say when the tree contradicts LTP's genus. That belongs with the secondary
  fill, in M11. M11 made the secondary file consistent with the primary, and left
  this question for the later correctness work.

**The policies, against M8's files.** Every policy uses type strains of species, with
scientific names preferred unless noted. "Kept" means the name-and-tree lineage stays
where it agrees with every rank the type strain has and goes deeper.

| Policy | Primary lines changed | Secondary added / removed / changed | I1 |
|---|---|---|---|
| M8 | | | 41 |
| unanimous, replaces | 2,608 | 105 / 2,368 / 23 | 43 |
| majority, replaces (any name class) | 2,589 | 63 / 2,397 / 11 | 40 |
| majority, kept | 2,521 | 3 / 2,397 / 7 | 25 |
| majority, kept, D3 cut | 2,556 | 3 / 2,397 / 42 | 25 |
| unanimous, kept, D3 cut | 2,526 | 0 / 2,368 / 52 | 25 |
| the same, with a phylum veto | 2,519 | 0 / 2,361 / 52 | 25 |
| the same, with a veto at phylum to order | 2,506 | 0 / 2,348 / 52 | 26 |
| the same, with rule 2 | 2,511 | 0 / 2,353 / 52 | 25 |
| **unanimous, kept, rule 2 (M9's choice)** | **2,476** | **0 / 2,353 / 17** | **25** |
| majority, kept, D3 cut, D16 by the tree | 2,804 | 3 / 2,401 / 122 | 79 |

- **The secondary file loses about 2,350 lines,** because their records are now
  complete through species in the primary file.
- **In M9's choice,** every one of the 2,476 changed primary lines is a record the type
  strain changes.
- **I1:** 17 of M8's 41 labels go and one comes, g__Mycoplasma: f__Metamycoplasmataceae
  (secondary 1); f__Mycoplasmataceae (primary 9, secondary 55).

## 4. Architecture

### 4.1 Relationship to duckdb-miint

- miintax is its own repository and depends on miint at runtime.
- **Promotion rule:** a function moves to miint when nothing about it is specific to GG2,
  meaning integrating any two taxonomies would need it. Candidates:
  - lineage parse and format;
  - splitting a label into base and suffix;
  - polyphyly detection;
  - nearest tip carrying a given label;
  - the invariant checks.
- Until a function is promoted, it is written in miintax with the semantics the miint
  version would have, so promotion (M14) is a swap verified by unchanged output.
- **Promoted (M14 Part 1):**
  - GTDB's lineages are parsed with `parse_lineage`; LTP's have no rank tags, so
    miintax keeps its positional parser for them;
  - base names and suffixes come from `gtdb_label` and `gtdb_species_label`;
  - NCBI's ranks are read through `lineage_rank`;
  - the nearest labeled tip is `tree_nearest_tip` (M5b);
  - polyphyly is miint's documented recipe, written in miintax on `gtdb_label`.
- **Promoted (M14 Part 2):** I1, I2 and I4, and the new I6, are miint's
  `taxonomy_violations`, the checks tax2tree's input store makes. `miintax check`
  reads an output's lines with `parse_lineage`.
- **Staying in miintax:** the GG2 format (seven ranks, `'; '`, empty tags, the
  species written with the lineage's genus), which is GG2's own; and I3, that every id
  is a tree tip.
- **miint functions used:** `gtdb_label`, `gtdb_species_label`, `lineage_rank`,
  `parse_lineage`, `read_gtdb_metadata` (`read_gtdb_qc_failed` until M10),
  `read_ncbi_taxdump`, `read_ncbi_taxdump_names`, `read_newick`,
  `taxonomy_violations`, `tree_ancestors` and `tree_nearest_tip` (`miintax.db.MIINT_FUNCTIONS`, checked on every connection), plus
  httpfs for remote inputs.

### 4.2 Runtime and dependencies

- Python 3.12 or later (Q4, decided). The `duckdb` package is pinned to the DuckDB version miint is
  built against, currently 2.0.0 (source commit `d54cbbe3df`). miint must be a release
  no older than `MIINT_MINIMUM` (Q14, M14): v1.2.0, the first with
  `taxonomy_violations` (M14 Part 2; v1.1.0 in Part 1).
- **Loading miint**, in `miintax.db.connect(database, extension=None)`. miint is
  required: every connection, in code and in tests, comes from `connect()` (M5a).
  - **Unsigned extensions are allowed** on every connection, because microbio.me's
    builds of miint are unsigned. Remove this once miint is installed from DuckDB's
    community repository, which is signed.
  - **miintax's own extension directory** (M14), for every connection, so for miint
    and the extensions DuckDB installs itself (httpfs, encodings):
    `MIINT_EXTENSION_DIRECTORY`, by default
    `${XDG_CACHE_HOME:-~/.cache}/miintax/duckdb-extensions`. In DuckDB's shared
    `~/.duckdb`, a miint another project installed from another repository (micov
    installs microbio.me's branch-head builds) makes `INSTALL` fail, so each project's
    run would force a reinstall. It doesn't follow `MIINTAX_CACHE_DIR`, which tests
    move.
  - **A local build:** with a path (`extension=` or `MIINT_EXTENSION`), `LOAD` it. This
    is the way to work on miint itself. An empty `MIINT_EXTENSION` counts as unset.
    - Local builds are stamped with DuckDB's commit hash rather than its version tag,
      so they fail DuckDB's version check.
    - `connect()` reads the stamp from the load error and compares it to
      `pragma_version().source_id`. It retries with `allow_extensions_metadata_mismatch`
      only if they are equal. Otherwise it raises `ExtensionVersionMismatch`, naming
      both versions.
  - **Otherwise, from the repository:**
    - `INSTALL miint FROM` the repository, then `LOAD miint`. The repository is
      `MIINT_REPOSITORY`, by default `https://ftp.microbio.me/pub/miint/tagged`, miint's
      release builds (M14). The builds beside it, under `/pub/miint`, follow every merge
      and report a commit hash. DuckDB's community repository served a stale miint,
      without the functions miintax calls, on 2026-11-18, so it isn't used yet.
    - Any install error is retried once as `FORCE INSTALL`. That covers a cached build
      from another repository, or a damaged one. So is a failed `LOAD`, on a fresh
      connection, since `INSTALL` does nothing while a damaged file is there (M14);
      if the retry fails too, both errors are reported.
    - The first install downloads miint into the extension directory: 71 MB for
      osx_arm64 at M5a; 117 MB for linux_amd64 at v1.2.1. After that, `INSTALL` does
      nothing, and a connection takes about 41 ms.
    - **An older miint is replaced:** `INSTALL` never upgrades, and a repository serves
      only its latest release, so an installed miint that isn't a release as recent as
      `MIINT_MINIMUM` is replaced once with `FORCE INSTALL` (M14).
    - `UPDATE EXTENSIONS (miint)`, on a connection from `connect()`, fetches a newer
      release.
    - A failed `FORCE INSTALL` leaves the cached build in place (checked 2026-11-05).
  - **The minimum release** (M14): the miint loaded must report a release tag no older
    than `MIINT_MINIMUM`, compared as `vX.Y.Z`, a `-rc.N` before its release, or
    `MiintUnavailable` names both versions. A local build may report a commit hash
    instead.
  - **A capability check:** every function in `MIINT_FUNCTIONS` (§4.1) must resolve, or
    the error names the missing ones.
  - **Recorded:** `build()` writes the miintax, DuckDB and miint versions it ran with to
    `build_info` (M14).
  - **Errors** (`MiintUnavailable`) name the source, DuckDB's version and platform, and
    the three variables: `MIINT_EXTENSION`, `MIINT_REPOSITORY` and
    `MIINT_EXTENSION_DIRECTORY`. A missing local file raises `FileNotFoundError`. Nothing falls back.
  - **History:** M1 deferred installing from the community repository, and raised
    `ValueError` without a path. M5a replaced that with the repository above.
- No other runtime dependencies. Development: pytest and ruff (Q3). Conda env:
  `miintax`.

### 4.3 Package layout

```
miintax/
  __init__.py     public API: connect, build
  constants.py    RANKS, GENUS, SPECIES, TAGS, STRAIN, LINEAGE_FIELDS; defined in one place
                  only
  sql.py          helpers for generating SQL: literals, identifiers, error samples
  db.py           connect(): installing or loading miint, its version checks and miintax's
                  extension directory
  lineage.py      SQL generators: parse lineages into structs of miint's shared schema,
                  base names and suffixes through miint, format structs into GG2 strings
                  and miint columns, taxon values, cutting a lineage below a rank, polyphyly
  sources.py      read and normalize GTDB, LTP and NCBI names; release shortcuts and cache
  corrections.py  LTP's per-record corrections, checked against the inputs (M13)
  overrides.py    curated lineages for tree tips, checked against the taxonomy and the
                  tree; applied last, by output.py (M17)
  exact.py        exact pass and NCBI-synonym pass
  tree.py         loading and checking the tree table
  phylo.py        polyphyletic pass, on miint's nearest-genome search; name_assignment
  typestrain.py   type-strain pass: GTDB's lineage for each LTP record's type-strain
                  genome, the tree as a check; ltp_assignment (M9)
  output.py       taxonomy tables (primary and secondary), provenance, TSV writer
  invariants.py   the invariant checks over an output's lines (M8)
  diff.py         comparing two outputs, joined with provenance (M8)
  pipeline.py     build(): records build_info, then runs the stages in order, from the
                  inputs to the outputs
  cli.py          `miintax build`, `check` and `diff`, on argparse
  data/           ltp-corrections.ndjson: the corrections build() applies by default,
                  each with its evidence; package data (M13)
tests/
  conftest.py     fixtures for each tier (§5.1)
  reference.py    the parity reference, checked against manifest.json and SHA256SUMS
  pass_inputs.py  pltax's test records and tree, builders for the passes' input tables,
                  and runners for the passes
  input_files.py  writers for small input files: GTDB TSVs, LTP csv, taxdump .dmp
  test_*.py
DESIGN.md  CLAUDE.md  README.md  pyproject.toml
```

### 4.4 Data model

Every stage is a table in one DuckDB database, in memory or in a file. Each stage reads only
tables from earlier stages. Intermediate tables are kept so they can be inspected in the
DuckDB shell. miint's tree functions take table names, so the polyphyletic pass also
creates views for them: `gtdb_tips` and `ltp_tips` (the GTDB and LTP ids that are tree
tips) and `phylo_label_tips` (the tips carrying a placed record's label).

**Lineage struct** (`lin`): miint's shared lineage schema, the type `parse_lineage`
returns (`lineage.LINEAGE_TYPE`; Q9, M14).

```
STRUCT(domain, phylum, class, "order", family, genus, species, strain)  -- all VARCHAR
```

- Each rank holds its name whole, as GTDB writes it: `Bacillota_A`, and at species the
  binomial, `Pseudomonas_E fluorescens_B`. `strain` is always NULL.
- A name miint's `gtdb_label` (at species `gtdb_species_label`) can't read is NULL, as
  pltax's parser left it: 249 of LTP 10_2024's names, 176 of them families, mostly
  `X_incertae_sedis`.
- Where a comparison needs a base name or a suffix (polyphyly, `taxon_value`, the genus
  keys of the consensus and of the secondary file's pieces), those functions split the
  name.
- A species is written, matched and keyed with its lineage's genus, not the genus
  written in it: in 56 LTP records the two differ (AF159453: genus *Rhizobium*,
  species *Pseudorhizobium banfieldiae*).
- **Until M14** the struct was pltax's: base names, a `<rank>_poly` field for each
  suffix, and the epithet alone at species. Tests that compare with pltax's tables read
  a lineage in that form (`tests/reference.to_pltax`).

| Table | Columns | Built in |
|-------|---------|----------|
| `gtdb_raw` | accession, gtdb_taxonomy, subset (`bacteria`/`archaea`; `failed` for qc_failed rows until M10), ncbi_species_taxid (BIGINT), gtdb_type_designation_ncbi_taxa (M9): the metadata as read | M3 |
| `ltp_raw` | accession, species, lineage: LTP's csv as read | M3 |
| `build_info` | item (`miintax`/`duckdb`/`miint`), version: what the build ran with | M14 |
| `build_inputs` | role (`GTDB metadata`/`LTP`/`NCBI taxdump`/`tree`/`LTP corrections`/`overrides`), source, release, path, bytes, sha256: each file the build read, recorded by the loader that read it: the source given, the release where there is one, the file's absolute path, its size and SHA-256 (DuckDB's `read_blob`). A taxdump directory is its `names.dmp` and `nodes.dmp`, a GTDB directory its metadata files; an LTP release's path is its csv's URL, the csv not being kept | M16 |
| `ncbi_names` | taxid, name, name_class, rank; `superkingdom` read as `domain` (M13), through miint's `lineage_rank` (M14) | M3 |
| `tree` | node_index, parent_index, name, branch_length, edge_id, is_tip (the `read_newick` schema) | M3 |
| `gtdb_lineage` | id (`G#########`), accession, subset, ncbi_species_taxid, gtdb_type_designation_ncbi_taxa (M9), lineage, lin; without the records whose lineage, as GTDB wrote it, has no label below the domain (M10). A lineage `parse_lineage` can't read, or a name `gtdb_label` can't split, fails the build, counting them and naming each by accession (M14) | M3 |
| `ltp_lineage` | id, lineage, lin: each LTP record's lineage with its species appended, its whitespace normalized and its correction applied (M13) | M3 |
| `ltp_correction_evidence` | accession, evidence: why each correction in the corrections file was made | M16 |
| `ltp_corrections` | accession, kind (`spelling`/`renaming`/`lineage`), original, corrected, found, ncbi, gtdb, outcome (`applied`/`already corrected`/`not in input`/`no evidence`/`stale`): each correction, the value LTP has, whether NCBI and GTDB confirm it (NULL for a lineage fix) and its outcome | M13 |
| `ltp_name_forms` | id, form (`written`/`lineage`), name, genus, ncbi_status (`scientific name`/`other name`/`unknown`), current: for each LTP record whose binomial names another genus than its lineage, both forms of its name, as matched (the genus's base name and the epithet's first word), NCBI's status of each and which is current. Where it is the binomial as written, `ltp_lineage`'s lin has taken its genus | M15 |
| `polyphyly` | rank, taxon, is_poly | M4 |
| `monophyletic` | rank, taxon, lin: each distinct GTDB lineage cut below the rank, for taxa that aren't polyphyletic | M4 |
| `ltp_taxa` | id, rank, taxon: each LTP record's taxon at each rank it has; at species and genus, each form's from `ltp_name_forms` too (M15) | M4 |
| `exact_candidates` | id, rank, method (`exact`/`ncbi_synonym`), lin, n_alternatives | M4 |
| `exact_assignment` | id, rank, method, lin, n_alternatives | M4 |
| `nearest_genome` | id, gtdb_id, distance, n_tied, lca_index: each LTP tip's nearest GTDB genome in the smallest clade holding one | M5b |
| `gtdb_tip_taxa` | id, rank, taxon: each taxon of each GTDB genome in the tree | M5b |
| `phylo_candidates` | rank, id, taxon, gtdb_id, gtdb_taxon, accepted | M5b |
| `phylo_assignment` | id, rank, matched_gtdb_id, lin, n_alternatives | M5b |
| `genus_checks` | id, method, genus, gtdb_id, nearest_genus, outcome (`agrees`/`chosen`/`cut`/`tied`/`no genus`), rank: each genus-level name match of a record in the tree, the match's method and genus, its nearest genome and that genome's genus, what the check did, and the row's rank after it (NULL: unassigned) | M15 |
| `species_checks` | id, method, species, gtdb_id, nearest_species, outcome (`chosen`/`cut`/`tied`/`no species`), rank: the same for each ambiguous species-level name match (M15 review) | M15 |
| `genus_consensus` | genus, rank, lin: for each GTDB genus base name, the most specific rank above genus whose label all its genomes share, and their lineage cut there; NULLs when they share no domain | M11 |
| `consensus_cases` | id, rank, lin, outcome (`extended`/`replaced`/`placement kept`/`cut kept` (M15)/NULL): each record without a genus whose LTP genus GTDB splits, its genus's consensus, and what the consensus does to it; NULL where its lineage agrees and is as deep | M11 |
| `name_assignment` | id, lin, method, rank, n_alternatives, matched_gtdb_id: each LTP record's lineage from its names and the tree, with the consensus parent (M11); `ltp_assignment` until M9 | M5b |
| `ltp_name_taxa` | id, name, taxid, name_class: each LTP record's NCBI species taxa, through the first form of its name NCBI knows, and the class of the name | M15 |
| `type_strain_genomes` | id, gtdb_id, taxid, name_class, name (M15): each LTP record's type genomes, the NCBI species taxid linking them, and the class and form of the name it was linked through | M9 |
| `type_strain_assignment` | id, rank, lin, n_genomes, n_lineages, matched_gtdb_id, tree_conflict, outcome (`used`/`name_deeper`/`contradicted`/`no_shared_rank`): each linked record's type genomes combined, and whether they are used | M9 |
| `ltp_assignment` | id, lin, method, rank, n_alternatives, matched_gtdb_id: every LTP record's final lineage | M9 (M5b–M8: the polyphyletic pass's final table) |
| `gtdb_labels` | rank, label, lin: each label GTDB uses at each rank, as a GG2 line writes it without the tag, and its GTDB lineage cut below it | M11 |
| `secondary_fill` | id, lin, anchor, piece, in_pieces, left_out: each LTP record whose final lineage lacks a rank, its line completed from LTP and anchored to GTDB, the anchor's rank (NULL without one), whether the anchor is the one piece of a genus GTDB has only in pieces that the final lineage allows, whether the genus is filled from LTP and GTDB has it only in pieces, and whether the line is left out. `WHERE in_pieces AND NOT piece` lists the lines that keep LTP's plain genus | M11 |
| `secondary_names` | id, written, line_genus, source (`LTP`/`NCBI`/`GTDB`/`none`), name: for each `secondary_fill` row with a species, LTP's binomial, the base name of the line's genus, and the published name in that genus its species takes, if any; `none` leaves the line out | M15 |
| `override_records` | line, tip, lineage, replaces, evidence, lin, replaced_lin, source (`ltp`/`gtdb`/`tree`): each line of the overrides file, its lineages read with `parse_lineage`, and which input has its tip; empty without a file | M17 |
| `override_tips` | id, line, lin, source, evidence, rank, replaced_line, new_ranks: each override, its deepest rank, the line it replaces in the primary file (NULL for none) and the ranks whose names it brings into the primary file | M17 |
| `override_clades` | rank, name, lines, n_tips, lca_index, intruders: each name the overrides bring into the primary file, at any rank, its tips' smallest clade, and the tips in it with a lineage without the name, another name or none at its rank (empty, or the build fails) | M17 |
| `taxonomy_primary`, `taxonomy_secondary` | id, domain, phylum, class, "order", family, genus, species, strain, lineage: the records written to the two TSVs; from M17, the overrides applied | M6 |
| `ledger` | the ledger's columns (§4.5): one row per record read, every LTP record, every GTDB genome (those with only a domain from `gtdb_raw`) and, from M17, each tip of the tree an override gives a lineage that no input has a record of, in that order, each in id order; NULL where a column doesn't apply, never `''` | M16 |
| `provenance` | id, source (`ltp`/`gtdb`/`tree`), method, rank, n_alternatives, matched_gtdb_id: one row per distinct id in `taxonomy_primary`; NULLs for GTDB records; method `override` and the deepest rank for an overridden tip (M17) | M6 |
| `lines` | file (`primary`/`secondary`), id, lineage: the lines of the two TSVs, a view of the taxonomy tables | M8 |
| `line_taxa` | file, id, lineage, domain … strain: each line's rank columns, which I1, I2, I4 and I6 check; a view of the taxonomy tables | M14 |
| `invariant_violations` | invariant, file, id, label, detail, all VARCHAR: one row per violation of I1–I4 (M8) and I6 (M14); empty when every invariant holds | M8 |

`miintax check` and `miintax diff` work in an in-memory database of their own. `check`
reads the TSVs into `lines`, reads their rank columns into the table `line_taxa`
with `parse_lineage` (M14), loads `tree` and creates `invariant_violations`. `diff`
reads `old_lines`, `new_lines`, `old_provenance` and `new_provenance` (empty for an
output without a database), and creates `output_diff(file, id, change, source, rank,
old_lineage, new_lineage, old_method, old_rank, new_method, new_rank,
new_n_alternatives, new_matched_gtdb_id)`: one row per line added, removed or changed,
with the most general rank that changed and each side's provenance for the id.

### 4.5 Output contract

- **Taxonomy tables** use the miint lineage schema, the same columns as
  `read_ncbi_lineage` and `taxonomy_lineage`:
  - `domain, phylum, class, "order", family, genus, species, strain`, all VARCHAR;
  - bare names with GTDB suffixes kept (`Bacillota_A`);
  - `species` as the binomial (`Agathobacter faecis`);
  - NULL where a rank is absent; `strain` is always NULL.

  They also have `id` and a formatted `lineage` column, in GG2's format
  (`d__X; p__Y; …; s__Genus epithet`), the string the TSVs carry (Q7, decided in M6).
- **Legacy files**, consumed by today's tax2tree: `<prefix>.primary.tsv` and
  `<prefix>.secondary.tsv`.
  - Each line is `id<TAB>d__X; p__Y; c__…; s__Genus epithet`, with no header.
  - Rows are sorted by lineage, then id.
  - Byte-for-byte compatible with pltax apart from the order of tied rows (D10).
- **Provenance** for every record (§4.6), in the database only (Q8, decided in M6).
- **The database** is kept, by default at `<prefix>.duckdb`. It holds every stage, the
  taxonomy tables and provenance. No parquet is written (Q8).
- **The ledger** (M16): `<prefix>.ledger.tsv.gz`, which `write_ledger` writes from the
  `ledger` table after `write_outputs` has written the two files, and only then: it
  records their SHA-256, and fails, naming the file, without them. UTF-8,
  tab-separated, gzipped, readable with `zcat` and with DuckDB's
  `read_csv(FILE, delim = '\t', comment = '#', header = true)`.
  - A header block of lines starting `# ` says what the file is: the build and when it
    was written (UTC), the software (`build_info`), each input (`build_inputs`: role,
    source, release, path, bytes, SHA-256), each file written with it and its SHA-256,
    the invariants (and, written with `--allow-violations`, that the files are for
    measuring, never a release), the rows, the format, and each column and each value
    of the coded columns, with what an empty field means.
  - Then a header row and one row per record, LTP's records first, then GTDB's genomes,
    each in id order. The columns: `id`, `source`, `accession`, `name`,
    `input_lineage`, `in_tree`, `primary`, `secondary`, `method`, `rank`,
    `n_alternatives`, `decision`, `correction`, `name_forms`, `ncbi_taxa`,
    `type_genomes`, `type_strain`, `name_match`, `nearest_genome`, `placement`,
    `checks`, `consensus`, `secondary_name`, `used_by`; `miintax/ledger.py` describes
    each, and the header block carries the descriptions.
  - `decision` says what the build did to the record, and why, in sentences from fixed
    templates (fixed by `tests/test_ledger.py`), in the order the build decides.
  - A field holding several values separates them with `; `. No field holds a tab, a
    line break, `#` (DuckDB's reader ends a row there) or `"`; the write fails, naming
    the records, if one would.
- **Invariants** (M8, Q10): the build checks I1–I4 and I6 before writing: I3 on its
  lines, the others on its taxonomy tables' rank columns, with miint's
  `taxonomy_violations` (M14). I6 (M14): every name is one tax2tree accepts, none
  empty, with whitespace at either end, starting with a rank prefix or holding `;`.
  While any is violated, no TSV is written and the build fails, naming the violations,
  which the database keeps in `invariant_violations`. `--allow-violations` writes the
  files anyway and logs every violation; it is for measurement, never for a release.
  From M11 the reference inputs hold every invariant.

### 4.6 Determinism and ambiguity

- Every choice is a deterministic function of the inputs. Ties are broken by a stated
  rule: the smallest lineage struct, then id. The exact pass orders by the GG2 string
  first, then the struct, so the choice can be read off the output (M4). Since M14 a
  struct compares by whole names, domain first; no choice on the reference inputs
  changed.
- Wherever pltax chose arbitrarily, miintax records `n_alternatives > 1`. M9 keeps the
  single deterministic choice for the records without a type genome: D1 moved to M10,
  and D3 and D16 were left for M15. Since M15, the tree chooses among several genus or
  species candidates of a record in it (`genus_checks`, `species_checks`), or the
  record keeps what they share; `n_alternatives` still counts them.
- Provenance per LTP record:
  - `method`: `type_strain` (M9), `exact`, `ncbi_synonym`, `phylogenetic`,
    `consensus` (M11), or NULL when unassigned;
  - `rank`: where it matched; for the consensus parent, the consensus rank; for a
    genus match the tree contradicts, the rank it is cut to (M15);
  - `n_alternatives`; for a type strain, the number of distinct lineages among its type
    genomes; for the consensus parent, 1, since no choice among lineages is made;
  - `matched_gtdb_id`: for a placement, the nearest genome; for a type strain, its
    smallest type genome id; NULL for the consensus parent.

### 4.7 Inputs and configuration

- **`miintax build` takes explicit inputs**, as paths, or release shortcuts (Q5).

  | Option | Notes |
  |--------|-------|
  | `--gtdb-metadata` | repeatable |
  | `--gtdb-release R` | instead of `--gtdb-metadata`: GTDB's release-R metadata, downloaded once |
  | `--ltp` | |
  | `--ltp-release LTP_MM_YYYY` | instead of `--ltp`: that LTP release's csv, downloaded once |
  | `--ltp-corrections PATH` | corrections to LTP's records, one JSON object per line; default miintax's own, `miintax/data/ltp-corrections.ndjson`; an empty file corrects nothing; a missing file exits 2 (M13) |
  | `--taxdump` | a `.tar.gz` or an extracted directory; omitted, NCBI's current dump, downloaded into the miintax cache once a day (M16) |
  | `--tree` | Newick only (Q6); required |
  | `--output PREFIX` | required; a file prefix, not a directory; its directory must exist; an existing `PREFIX.primary.tsv`, `PREFIX.secondary.tsv` or `PREFIX.ledger.tsv.gz` (M16) is refused |
  | `--database PATH` | default `PREFIX.duckdb`; `:memory:` keeps nothing; an existing file is refused |
  | `--miint-extension PATH` | |
  | `--allow-violations` | write the TSVs even if an invariant is violated (M8, §4.5) |

  Exactly one GTDB source and one LTP source are given. `--gtdb-qc-failed` was removed
  in M10, so it is now an unrecognized argument. An argument error exits 2, before
  anything is created. miint is loaded before the database is created, so a miint that
  fails to load leaves no file. A failure during the build prints `miintax: error: …`
  and exits 1; a partial database is kept for inspection, and the message says where
  it is. Both TSVs are checked before either is written.

  A build whose outputs violate an invariant writes no TSV and exits 1, unless
  `--allow-violations` is given (§4.5). After the two files, a build writes the ledger,
  `PREFIX.ledger.tsv.gz` (M16), and an existing one is refused as the TSVs are.

  A release shortcut (`--gtdb-release R`, `--ltp-release LTP_MM_YYYY`) downloads its
  files once into the miintax cache (`$MIINTAX_CACHE_DIR`, else
  `${XDG_CACHE_HOME:-~/.cache}/miintax/`), and later runs read them from there.
  - **GTDB:** miint's readers download the release (`release := R`) and keep its files
    as served under `gtdb/<release>/`. miintax points miint's `miint_gtdb_url` and
    `miint_gtdb_cache_dir` at its own server and cache for the read, and restores them.
    miint trusts a complete cached file, so a cache shared between two GTDB mirrors is
    not refused; miintax's own cache did refuse it until M5b.
  - **LTP:** read through httpfs once and cached as parquet under `ltp/`. Its download
    URL is looked up in its release API (M3 plan). The csv is downloaded once, and its
    URL, size and SHA-256 are kept in the parquet's metadata (M16); a release cached
    before M16, without them, is refused, naming the file, which can be removed.
  - **NCBI** (M16): with no `--taxdump`, NCBI's current dump is downloaded, as served,
    to `ncbi/taxdump-YYYY-MM-DD.tar.gz` under the UTC date, and read from there; that
    day's later builds reuse it. miint's own download is never used: miint doesn't
    expose its file, so the build couldn't record its checksum.
- **`miintax check PREFIX --tree NEWICK [--details PATH]`** (M8) checks I1–I4 and I6
  on `PREFIX.primary.tsv`, `PREFIX.secondary.tsv` and the tree, so any output can be
  checked, pltax's included. It reads the lines with `parse_lineage` (M14): a line it
  can't read is malformed, and the check exits 2. It prints a report; `--details` writes every violation as
  a TSV with a header, to a file that must not exist.
- **`miintax diff OLD NEW [--old-database PATH] [--new-database PATH] [--details PATH]`**
  (M8) compares two outputs, given as prefixes, line by line, joined with each side's
  provenance from its database, by default `PREFIX.duckdb` when it exists. A database
  whose taxonomy tables don't hold exactly the files' lines is refused, since its
  provenance belongs to another build. It prints a summary; `--details` writes every
  changed line as a TSV, to a file that must not exist.
- `check` and `diff` both take `--miint-extension`, and exit as diff(1) does: 0 when
  every invariant holds or the outputs are identical, 1 when one is violated or they
  differ, 2 on a usage error or an unreadable or malformed input.
- **GTDB inputs are read by miint** (`read_gtdb_metadata`): a `.tsv` or `.tsv.gz` file, a URL, or a directory holding one release's files. A
  metadata file is named for its domain, as GTDB names them (`bac120_metadata_r232.tsv.gz`,
  `ar53_…`). Parquet is no longer read for GTDB: pltax's GTDB caches can't be inputs.
  GTDB's `qc_failed` file isn't read (M10).
- **LTP's file type comes from the suffix.** `.parquet` (pltax's LTP cache layout) is
  read with `read_parquet`. Anything else is LTP's csv: no header, tab-separated, `"` as
  quote and escape, cp1252. The dialect is never guessed.
- **No state relative to the current directory and no side effects at import.** NCBI data
  is read through miint, from a taxdump given or the dump miintax caches.
- **LTP encoding.** LTP is read as cp1252 (`encoding = 'windows-1252'`, through DuckDB's
  `encodings` extension), exactly as pltax decoded it.
  - A byte cp1252 leaves undefined fails, as it did in pltax.
  - A parquet input holding U+0080–U+009F, which cp1252 never decodes to, fails as
    well.
  - Decided in M3's review; the original design read latin-1 and failed on any byte
    from 0x80 to 0x9F.

### 4.8 Python and SQL

- **Prefer DuckDB.** Anything DuckDB does cleanly and easily is done there: I/O
  (network included), parsing, set operations and checks. Python generates SQL that
  repeats per rank, and runs the stages in order.
- **The nearest-genome search** is miint's `tree_nearest_tip`, which was published on
  2026-11-10. The search was once to be the one exception: a bottom-up pass in Python
  over the `tree` table. On the reference inputs the search takes 0.08 s, and the whole
  polyphyletic pass 0.19 s.

### 4.9 Errors and logging

- Validation errors raise and name the ids or values at fault.
- Each stage logs its counts through the standard `logging` module, e.g. matches per rank
  and method, as pltax does.

## 5. Testing

### 5.1 Tiers

| Tier | Needs | Content | Budget |
|------|-------|---------|--------|
| unit | miint (installed on first use, or `MIINT_EXTENSION`); in-memory DuckDB | SQL and Python on small fixtures written inside each test, including miint's readers | under 15 s for the whole tier, run in parallel (from M15, for now: the user, 2026-12-04; M15 left it at 11.8–12.8 s). Under 10 s from M11 to M14 (serially about 27 s). Before M11 it ran serially: 15 s until M8, 20 s until M9, 25 s until M11 |
| component parity | `MIINTAX_PARITY_DIR` | each stage's tables against pltax's intermediate tables on real inputs | minutes |
| end-to-end parity | `MIINTAX_PARITY_DIR` | the full build against `ref1` (§5.3) | minutes |

miint is not a tier: it is required (M5a). Every test connection comes from
`miintax.db.connect`. If miint doesn't load, the run stops before any test, with the
reason (`pytest.UsageError`, exit code 4); nothing is skipped. Loading miint costs about
41 ms per test. The same check, in pytest-xdist's controller before any worker starts,
installs the extensions DuckDB would install on first use (encodings, httpfs): on an
empty extension directory the workers would each install them at once, and all but one
fail on the directory's lock (M14; one of two such runs failed so).

A parity tier whose requirement is missing is skipped with a stated reason, the same
pattern as miint's `require-env`. The parity tiers check the sha256 sums in
`manifest.json` before running.

**Tests run in parallel** (M11, the user, 2026-11-16), with pytest-xdist: `pyproject.toml`
passes `-n auto --dist loadfile`, so there is one worker per CPU and a file's tests share
one. A parity file's builds, about 4 GB each, then run one at a time, but different
files' builds run at once: all tiers together peaked at 13.7 GB over 14 workers, without
swapping, on the 36 GB development machine. pytest needs pytest-xdist, from the `dev`
extra; without it, it stops with "unrecognized arguments: -n --dist". Nothing in the
tests needed changing: each writes under its own `tmp_path`, the test GTDB servers bind
free ports, and environment changes go through `monkeypatch`. Each worker hashes the
parity files it reads. `pytest -n 0` runs the tests serially, for debugging.

### 5.2 Test intent

Every test states what it pins down and why that matters (the user's Rule 7). A test that
pins a pltax defect says so and names the milestone that changes it.

### 5.3 Parity

- **Reference:** `../miintax-parity/`, holding two pltax runs on identical inputs plus
  `manifest.json` and `README.md`.
- **Definition** (M6 exit; amended in M6's plan, 2026-11-10). Let:
  - *U* be pltax's unstable ids, those that differ between ref1 and ref2
    (`unstable.{primary,secondary}.ids`);
  - *A* be the ids miintax flags as ambiguous: `n_alternatives > 1` in
    `exact_assignment` **or** in `ltp_assignment`. The exact pass's flag counts too,
    because M5b's review moved 7 unstable records (Pseudomonas 5, Roseateles 2) from an
    ambiguous genus synonym to the tree, which leaves their final `n_alternatives` at 1;
  - *P* be the LTP ids outside *A* whose final `(lin, rank, method)` differs from
    pltax's final state (`components/ltp_after_polyphyletic.parquet`). These are the
    polyphyletic pass's differences by decision, each in one of M5b's explained
    categories (§3.5, pinned by `test_parity_phylo`).

  Then, for both files:
  1. Every line for an id outside *U* ∪ *A* ∪ *P* is byte-identical to ref1's.
  2. The id sets match outside *U* ∪ *A* ∪ *P*.
  3. *U* ⊆ *A*. Every place pltax was unstable must be one miintax recognizes as
     ambiguous; otherwise we haven't found the source of the instability.

  M6's prototype measured |*A*| = 351 (315 from the exact pass, 344 final) and |*P*| =
  569, and *U* ⊆ *A* for both files:

  | File | miintax | ref1 | Excluded ids, miintax / ref1 | Kept lines, byte-equal |
  |---|---|---|---|---|
  | primary | 29,625 | 29,625 | 836 / 836 | 28,789 |
  | secondary | 4,944 | 4,897 | 821 / 774 | 4,123 |

  The secondary file's 47 extra lines are all for ids in *P*: where the tree conflicts
  with a record's name, its lineage is cut above genus, and the secondary fill
  completes it. Lines are compared as sets, since ref1 orders tied lineages
  arbitrarily (D10).
- **From M9 (decided 2026-11-13):** a fourth set, *T*, is excluded with *U*, *A* and
  *P*.
  - *T* holds the LTP ids whose final lineage (`ltp_assignment`) differs from their
    name-and-tree lineage (`name_assignment`): the type strain's changes, by decision.
    On the reference inputs there are 2,908, in the categories listed in M9's Part 1
    result.
  - *A* and *P* are computed on `name_assignment`, which holds what `ltp_assignment`
    held through M8.
  - *U* ⊆ *A* still holds.
  - M9's build, with *T* excluded:

    | File | miintax | ref1 | Excluded ids, miintax / ref1 | Kept lines, byte-equal |
    |---|---|---|---|---|
    | primary | 29,625 | 29,625 | 2,791 / 2,791 | 26,834 |
    | secondary | 2,591 | 4,897 | 322 / 2,628 | 2,269 |

    The secondary file holds the records whose lineage stops above species. 2,353 of
    them now reach species through their type strain, so their secondary lines are
    gone.
- **From M10 (decided 2026-11-13):** a fifth set, *Q*, the GTDB ids the build leaves
  out by decision: `qc_failed`'s genomes, which the test reads from GTDB's file
  (151,024 ids), and records with only a domain (none in the r232 metadata). ref1 has
  a primary line for each of the 825 that are tree tips. M10's build, with all five
  sets excluded:

  | File | miintax | ref1 | Excluded ids, miintax / ref1 | Kept lines, byte-equal |
  |---|---|---|---|---|
  | primary | 28,800 | 29,625 | 2,777 / 3,602 | 26,023 |
  | secondary | 2,591 | 4,897 | 309 / 2,615 | 2,282 |

  *A* = 350, *P* = 547 and *T* = 2,907; M10's plan explains each record that moved.
- **From M11:** *P* also holds the records whose lineage the consensus parent changes,
  since it is part of the polyphyletic pass and of `name_assignment`: *P* = 671. *A*,
  *T* and *Q* don't change. M11's build, with all five sets excluded:

  | File | miintax | ref1 | Excluded ids, miintax / ref1 | Kept lines, byte-equal |
  |---|---|---|---|---|
  | primary | 28,800 | 29,625 | 2,800 / 3,625 | 26,000 |
  | secondary | 2,590 | 4,897 | 331 / 2,638 | 2,259 |

  Every secondary line the anchor changes is for an id in *P*, so this comparison can't
  see the anchor; its unit tests and I1 pin it.
- **From M11's addendum (decided 2026-11-17):** a sixth set, *S*, the LTP ids whose
  secondary line takes the one piece of a genus GTDB has only in pieces that their
  final lineage allows (`secondary_fill WHERE piece`): pltax wrote LTP's genus, and
  miintax writes GTDB's piece. Only their secondary lines change, so *S* is excluded
  from the secondary file's comparison alone (the user, 2026-11-17, from the
  addendum's review). On the reference inputs *S* holds AB936074. With *S* excluded
  from the secondary file:

  | File | miintax | ref1 | Excluded ids, miintax / ref1 | Kept lines, byte-equal |
  |---|---|---|---|---|
  | primary | 28,800 | 29,625 | 2,800 / 3,625 | 26,000 |
  | secondary | 2,590 | 4,897 | 332 / 2,639 | 2,258 |
- **From M13 (decided 2026-11-18):** a seventh set, *C*, the LTP ids whose parsed
  lineage (`ltp_lineage.lin`) differs from pltax's (`components/ltp_lineage.parquet`):
  the records the corrections and the whitespace normalization change, by decision.
  *C* is excluded from both files, and *P* and *T* are taken outside *C*, so they stay
  the polyphyletic pass's and the type strain's differences. On the reference inputs
  *C* = 29, *P* = 666 and *T* = 2,906; *A*, *Q* and *S* don't change. M13's build:

  | File | miintax | ref1 | Excluded ids, miintax / ref1 | Kept lines, byte-equal |
  |---|---|---|---|---|
  | primary | 28,800 | 29,625 | 2,815 / 3,640 | 25,985 |
  | secondary | 2,574 | 4,897 | 329 / 2,652 | 2,245 |
- **Component parity** applies the same definition to intermediate tables. It uses a
  one-time dump of pltax's intermediate tables taken from a third pltax run (§6, M0).
  From M13, `ltp_lineage` equals pltax's except for the 5 records M13 changes when LTP
  is loaded (AJ288899 and HQ223108, now corrected after loading; KF303137, OP696622 and
  LC314802), with pltax's strings compared after normalizing their whitespace.

### 5.4 Measuring fixes (M9–M13)

Each fix milestone's exit report includes:
- the invariant report from M8 before and after;
- `miintax diff` against the previous milestone's output, with every changed record
  explained by its provenance.

The baseline is rebuilt from git, not stored (decided in M8): the previous milestone's
commit is checked out in a worktree and built on the reference inputs. A commit before
M11 violates I1 on them (D9), so its build needs `--allow-violations`; from M11 a build
passes without it.

## 6. Milestones

Each milestone lists its goal, scope, deliverables, failing tests to write first, exit
criteria, whether it needs a plan, and its open questions.

### M0: Baseline, reference outputs, design

*Status: done (2026-11-04). Plan: not required. No code, so no test phases.*

Done:
- Baseline commit `8340342` on `main` (pltax snapshot), and branch `miintax`.
- Conda env `miintax`: Python 3.12, duckdb 2.0.0, pytest. The local miint build loads
  (same DuckDB commit).
- Reference outputs in `../miintax-parity/` with a manifest of input sha256 sums.
- Cross-checks:
  - DuckDB reads the LTP csv identically to pltax (20,286 rows).
  - miint's taxdump parse is identical to pltax's skbio parse (4,121,680 rows).
  - The tree is numbered in postorder.

- (Q2) pltax's intermediate tables are in `../miintax-parity/components/`, made by
  `dump_components.py` from a third run:
  - `gtdb_lineage`: 1,052,365 rows;
  - `ltp_lineage`, `ltp_after_exact` and `ltp_after_polyphyletic`: 20,286 rows each;
  - `polyphyly`: 242,175 rows;
  - that run's outputs, `ref3.*`.

  ref3 differs from ref1 on 223 primary ids, all inside the unstable set, so a third
  run found no new instability.

Approved and committed as `M0: design document`.

### M1: Project skeleton

*Status: done (2026-11-05); reviewed and approved. Plan: not required.*

- **Goal:** an installable, empty `miintax` package with tests running and the agent
  context in place.
- **Scope:**
  - `pyproject.toml`: name `miintax`, dependency `duckdb==2.0.0`, `dev` extra,
    pytest configuration (`testpaths = tests`, markers per tier).
  - Remove `pyrightconfig.json`.
  - `constants.py`, `db.py`, `tests/conftest.py`, CLAUDE.md, README.md.
  - `pltax/` stays until M7, outside `testpaths`.
- **Red tests:**
  - `RANKS` order and `TAGS`, which every later stage depends on.
  - `connect(extension=<missing path>)` raises and names the path.
  - The version-stamp check: a matching stamp is accepted; a different one raises and
    names both versions. This is tested as a pure function on the error text.
  - miint tier: `connect()` exposes `read_newick`.
- **Exit:** the unit and miint tiers are green, and you have reviewed CLAUDE.md.
- **Questions:** Q3 and Q4, both decided (see §9). Version `0.1.0.dev0`.
- **Result:** after the review fixes, the unit tier has 12 passed and 1 skipped with
  its reason. With `MIINT_EXTENSION`: 13 passed in under 1 s, including loading the
  local miint build through the build-stamp check, and the same with a literal `~` in
  the path. `ruff check` and `ruff format --check` are clean.
- **`/code-review` (medium):** 10 findings, each verified.
  - **Fixed, with tests:**
    - The retry also bypassed the platform and C-API checks. Confirmed in DuckDB's
      `GetInvalidMetadataError`, which adds a platform mismatch after the version
      sentence. Only a version-only mismatch is now retried.
    - `~` in the extension path was not expanded.
    - An explicit `extension=''` fell back to `MIINT_EXTENSION`.
    - The no-extension `ValueError` had no test.
  - **Fixed in tests or infrastructure:**
    - The miint test now closes its connection and binds the path as a parameter.
    - The `miint` marker now drives the skip in conftest, and the fixture fails if a
      test uses it without the marker.
    - `_duckdb_source_id` no longer creates DuckDB's process-wide default connection.
  - **Documented:** pltax can't be reinstalled from this branch, because
    `pyproject.toml` now describes miintax. CLAUDE.md says to rebuild it from a
    worktree at `8340342`.
  - **Refuted:** "abbreviated hashes compared exactly". DuckDB's CMake always cuts the
    hash to exactly 10 lowercase characters (minimum length 10), for local builds and
    wheels alike.
  - **Confirmed by the user:** deleting `pyrightconfig.json` was covered by their
    2026-11-04 request to remove pyright.
- **Deviations:**
  - The `miintax` console script moves to M6, where the CLI it would call is written.
  - The community-install fallback (§4.2) is deferred. With no extension path,
    `connect()` raises `ValueError` instead. No test can cover the community path
    without network access and a community build for DuckDB 2.0.0. It returns with Q14,
    or in M6 if the CLI needs it first. The `ValueError` guard got its test in review.
  - Fixtures and markers for later tiers (`con`, parity) are added by the milestones that
    first use them.
  - `miintax/__init__.py` was created in the red phase so the package could be installed.
  - DuckDB 2.0 relations have no `fetchone()`. The first green run failed on this in
    `db.py` and in the miint-tier test. The test's API call was corrected; its expected
    value is unchanged.
  - Refactor: `connect()` closes the connection whenever loading fails. Otherwise the
    connection survives inside the exception's traceback, and a file database stays
    locked while the caller handles the error.

### M2: Lineage parsing and formatting (faithful)

*Status: done (2026-11-05); reviewed and approved. Plan: not required; Appendix
A.1–A.2 is the specification.*

- **Goal:** SQL that reproduces pltax's `lineage_to_struct`, `struct_to_lineage` and
  `get_polyphyletic_labels`.
- **Deliverables** (`lineage.py`):
  - `parse_lineages(con, source, id_col, lineage_col, target)`;
  - expressions that format a struct to a GG2 string and to miint columns;
  - `taxon_value(rank)`, `scrub_below(rank)`, `build_polyphyly(con)`.
- **Red tests:**
  - Port these cases from pltax's `test_expr`:
    - extracting a label, general and species;
    - extracting a suffix, general and species;
    - removing a tag (`s__` alone becomes NULL; a different rank's tag is left in place);
    - splitting short lineages (missing ranks become NULL);
    - `lineage_to_struct`, 4 cases including RUG191;
    - `struct_to_lineage`, 4 cases including the binomial whose genus part is corrected;
    - `get_polyphyletic_labels`.
  - New cases:
    - Unicode whitespace stripped at both ends, including non-breaking space;
    - DuckDB's `regexp_extract` returning `''` where polars returns NULL;
    - species uses the first token of the epithet;
    - a NULL struct formats as `d__; p__; …; s__`;
    - an empty bare name becomes NULL;
    - genus NULL with a species epithet present formats as `s__ epithet`, a pltax quirk
      that is kept.
  - Not ported: `add_tag`, `add_poly`, `niceify_gtdb` (unused); `get_ncbi_taxid` and
    `get_genbank_*` (no effect on output, D13); the constant-manager, cache and NCBI tests
    (replaced by DuckDB or miint).
- **Exit:**
  - The unit tier is green.
  - Component parity: structs for every GTDB r232 row and every LTP row equal pltax's.
- **Risk:** pltax's regexes (Rust) and DuckDB's (RE2) behave differently somewhere,
  especially on Unicode. Component parity on the full data is the check.
- **Result:**
  - After the review fixes, the unit tier has 59 passed and 5 skipped with their
    reasons. With both variables set, 64 pass in under 3 s.
  - Component parity holds on the full data:
    - all 1,052,365 GTDB r232 lineages and all 20,286 LTP lineages parse to pltax's
      structs;
    - the polyphyly table equals pltax's (242,175 rows);
    - formatting pltax's final structs reproduces all 29,625 lines of its primary file.
  - The parity tests can fail: with the trim limited to ASCII whitespace, LTP parity
    fails on 58 rows.
  - Checked before writing the SQL: DuckDB's `.` doesn't match a newline and `$`
    anchors only at the end of the text, as in polars. `split_part`, `concat` and `||`
    treat NULLs as polars' counterparts do.
  - `ruff check` and `ruff format --check` are clean.
- **`/code-review` (medium):** 9 findings, each verified.
  - **Fixed, with tests:**
    - The parity fixture raised a bare `KeyError` for a name the manifest doesn't
      list. It now fails with the name.
    - The fixture's checks moved to `tests/reference.py` (`ParityReference`), which has
      unit tests that need no reference data. The fixture also read the manifest again
      for every test, hashed whole files in memory, and cached verified files by name
      only. Now there is one reference object per directory, and files are hashed as a
      stream.
    - `lineage.py` wrote `'genus'` and `'species'` as literals. `GENUS` and `SPECIES`
      now come from `constants.py`, so a misspelt rank is an import error.
    - The unit tier didn't show that species polyphyly keys on the whole epithet, unlike
      `taxon_value`. A test now does, and `build_polyphyly` says why.
    - Test inputs held invisible non-breaking, em and ideographic spaces. They are now
      written as `\u` escapes; the strings are unchanged.
  - **Refuted, measured:** two findings proposed fewer regex calls, by one
    `regexp_extract` per rank for both groups and by `substr` in place of `remove_tag`'s
    regex. `parse_lineages` takes 0.36 s on all 1,052,365 GTDB lineages; `substr` saves
    0.1 s and gives the same structs. Neither is worth moving the code away from pltax's.
- **Deviations:**
  - The label regexes live in `constants.py`, as §4.3 says, and not in `lineage.py`.
  - `remove_tag` tests `x <> tag` where pltax compares lengths. For a value that
    starts with the tag, the two are equivalent.
  - At the user's request, code, tests and `pyproject.toml` no longer cite this
    document's section or risk markers; CLAUDE.md states the rule. Defect tags such as
    `# pltax defect D8: changes in M13` stay until their fix milestone.

### M3: Sources

*Status: done (2026-11-05); reviewed and approved. Plan: required (the input interface).*

- **Goal:** read and normalize every input exactly as pltax does.
- **Scope:**
  - GTDB metadata and `qc_failed` from tsv, tsv.gz or parquet. Column names lowercased
    with spaces replaced by underscores. In `qc_failed`, the first `Actinomycetia` becomes
    `Actinomycetes`. The G-accession is derived from the accession.
  - The LTP csv:
    - the encoding guard;
    - the first ` Bacteria` becomes `Bacteria`;
    - the species is appended to the lineage;
    - the lineage-error corrections;
    - the KF303137 correction, keeping D6.
  - NCBI names plus each node's rank, through miint. The tree, through `read_newick`.
  - The no-effect code (D13) is left out, with a note here.
- **Red tests:**
  - A small fixture file for each reader.
  - G-accessions: `RS_GCF_001405615.1` becomes `G001405615`; an accession that doesn't
    match the pattern gives NULL.
  - One test per correction.
  - The encoding guard raises.
  - Loading the tree rejects numbering that isn't postorder or contiguous.
  - miint tier: `read_newick` numbers nodes in postorder with siblings in Newick order.
- **Exit:**
  - The unit and miint tiers are green.
  - Component parity: `gtdb_lineage` and `ltp_lineage` equal pltax's on real inputs.
- **Questions:** Q5, Q6 and Q17, decided 2026-11-05 (see §9). GTDB's `subset` is derived:
  `failed` for rows from the qc_failed input, otherwise `archaea` or `bacteria` from the
  lineage's domain. LTP's current download location was found through its release API
  (below).

#### M3 plan

Approved 2026-11-05. Network I/O stays in DuckDB (httpfs and json), with no urllib.

**Spot checks** (2026-11-05):
- GTDB: `https://data.gtdb.ecogenomic.org/releases/release{R}/{R}.0/` holds
  `bac120_metadata_r{R}.tsv.gz`, `ar53_metadata_r{R}.tsv.gz` and
  `auxillary_files/qc_failed_r{R}.tsv` for r220, r226 and r232.
- LTP:
  - The site moved to `https://bioinfo.uib.es/ltp/`. pltax's URL
    (`…/mmg/ltp/wp-content/uploads/ltp/LTP_{V}.csv`) now returns HTML with status 200.
  - The public API `https://biocom.uib.es/opucheck-backend/api/releases` lists releases
    and their files; `read_json` reads it in about 1 s.
  - `…/api/releases/01_24_2` serves `LTP_10_2024.csv`, byte-identical to the manifest's
    `ltp_csv` (sha256 `dd065dff…`).
  - File ids are opaque.
  - `LTP_02_2026` appears twice in the listing.
  - Releases from 2026 on ship a differently named "LTPlus" csv.
  - `LTP_12_2020`'s file is the lowercase `ltp_12_2020.csv`.
- NCBI: `pub/taxonomy/taxdump.tar.gz` is the current dump. The dated monthly archives
  (`taxdump_archive/taxdmp_YYYY-MM-01.zip`) are zip files, which miint doesn't read.
- DuckDB:
  - httpfs installs for duckdb 2.0.0.
  - Reading r232's ar53 file by URL takes 18.9 s by default and 4.0 s with
    `SET force_download = true`.
  - The dead LTP URL read with the LTP dialect raises `File is not latin-1 encoded`.
- Tree: `read_newick`'s 331,270 tip names equal those pltax gets from `bp`. miint's docs
  don't promise postorder numbering.
- LTP csv: tab, no header, `"` as quote and escape, latin-1, all VARCHAR reproduces
  pltax's parquet cache row for row. Without quoting, 651 rows differ.
- r232: all 1,052,365 GTDB rows have a G-id, all distinct. No `qc_failed` lineage
  contains `Actinomycetia`, so that correction is kept but changes nothing in r232.

##### API and behavior

###### `miintax/lineage.py`
- `parse_lineages(con, source, id_col, lineage_col, target, keep=())`:
  - Each column in `keep` is carried through every CTE unchanged. The output is
    `(id, *keep, lin)`.
  - `source` may be a table name or a parenthesized query; it is inserted as given.
  - The existing M2 behavior and tests are unchanged.

###### `miintax/sources.py`: inputs

Every reader takes a path or a URL. DuckDB reads either, and httpfs autoloads for
`http(s)://`.

**`g_accession(x)`:**
- The SQL is `nullif('G' || regexp_extract(x, '_([0-9]{9})\.', 1), 'G')`.
- This is pltax's `extract(...).pad_start(10, 'G')`: no match gives NULL.

**`read_table(con, source)`** returns SQL for one input:
- `.parquet` is read with `read_parquet(source)`.
- Anything else is read with
  `read_csv(source, delim='\t', header=true, quote='"', escape='"', all_varchar=true)`.
  DuckDB decompresses `.gz` itself.
- It runs DESCRIBE, then builds `SELECT "Orig Name" AS orig_name, …`: names are
  lowercased and spaces become `_`.

**`load_gtdb(con, metadata, qc_failed=None)`:**
1. Creates `gtdb_raw(accession, gtdb_taxonomy, subset)` as a UNION ALL, in pltax's order:
   - the qc_failed rows first, with `subset = 'failed'`;
   - then each metadata input, in the order given.
   - For metadata rows, `subset` comes from `split_part(gtdb_taxonomy, ';', 1)`:
     `d__Archaea` gives `archaea` and `d__Bacteria` gives `bacteria`.
   - Any other domain raises, naming up to 5 accessions.
   - A missing `accession` or `gtdb_taxonomy` column raises, naming the source and the
     columns found. An HTML page read as GTDB fails here.
2. Creates `gtdb_lineage(id, accession, subset, lineage, lin)` by calling
   `parse_lineages` over this query:
   ```sql
   (SELECT g_accession(accession) AS id, accession, subset,
           CASE WHEN subset = 'failed'
                THEN regexp_replace(gtdb_taxonomy, 'Actinomycetia', 'Actinomycetes')  -- first only
                ELSE gtdb_taxonomy END AS lineage
    FROM gtdb_raw)
   ```
   with `keep=("accession", "subset", "lineage")`.
3. Logs the row count for each subset. Logs a warning with counts for NULL ids and for
   duplicate ids, and keeps those rows (pltax does the same; M8 turns this into an
   invariant).

**`load_ltp(con, source)`:**
1. Creates `ltp_raw(accession, species, lineage)`:
   - a `.parquet` source has pltax's cache layout: `accession_ltp`,
     `lineage_ltp_species`, `lineage_ltp`. miintax's own LTP cache uses the same layout;
   - anything else is LTP's csv, read with
     `read_csv(source, delim='\t', header=false, quote='"', escape='"', encoding='windows-1252', auto_detect=false, columns={5 named VARCHAR columns})`.
     A different column count, such as an HTML page has, fails in DuckDB.
2. **Encoding guard.** Characters U+0080–U+009F mean the file wasn't decoded as cp1252.
   - For a csv, DuckDB's cp1252 decoder refuses cp1252's undefined bytes itself.
     `load_ltp` re-raises its error as a `ValueError` naming the file. (The plan read
     latin-1; M3's review switched to cp1252.)
   - For a parquet input, which is already decoded, a SQL check raises a `ValueError`
     naming up to 5 accessions.
3. Creates `ltp_lineage(id, lineage, lin)` by calling `parse_lineages` with
   `keep=("lineage",)` over this query:
   ```sql
   (SELECT accession AS id,
           CASE WHEN accession = 'KF303137' THEN '<KF303137 lineage>'                 -- D6: drops species
                ELSE regexp_replace(regexp_replace(
                       regexp_replace(lineage, ' Bacteria', 'Bacteria') || ';' || species,
                       'Bdellovibrionota;Bdellovibrionota', 'Bdellovibrionota'),     -- AJ288899
                       'Actinomycetota;;Thermoleophilia', 'Actinomycetota;Thermoleophilia')  -- HQ223108
           END AS lineage
    FROM ltp_raw)
   ```
   - Each `regexp_replace` without `'g'` replaces only the first match, like polars'
     `str.replace`.
   - `||` gives NULL if either part is NULL, like `concat_str`.
   - The corrections are kept as a data tuple in the module, one entry per accession
     with a comment.

**`load_ncbi(con, taxdump=None)`** creates `ncbi_names(taxid, name, name_class, rank)`
from `ncbi_names_query(taxdump)`:
```sql
SELECT n.taxid, n.name, n.name_class, t.rank
FROM read_ncbi_taxdump_names(src) n JOIN read_ncbi_taxdump(src) t ON t.node_index = n.taxid
```
- `taxdump=None` calls both readers with no argument: miint's current dump, cached by
  miint.
- This needs miint.

###### `miintax/sources.py`: release shortcuts

The base URLs are module constants and also keyword parameters. Tests point them at local
directories laid out like the servers, so the same SQL runs with no network and no
monkeypatching.

**`gtdb_release_urls(release, base=GTDB_BASE)`** returns
`{"metadata": [bac120, ar53], "qc_failed": …}`, following the GTDB pattern above.

**`ltp_release_url(con, release, listing=LTP_RELEASES, downloads=LTP_RELEASES)`:**
- `LTP_RELEASES` is `https://biocom.uib.es/opucheck-backend/api/releases`. It is both
  the listing and the prefix of every file URL.
- The two parameters are separate because a local stand-in can't have one path be both
  a file and a directory.
- Reads the listing with `read_json(listing)`, and each release's file ids and names
  with `[f.id FOR f IN r.files]`. DuckDB 2.0 rejects the old `x -> …` lambda syntax.
- Requires exactly one release with that id. The release must contain exactly one file
  whose name, ignoring case, is `{release}.csv`.
- Returns `{downloads}/{file id}`.
- A missing or duplicated release raises, listing the candidates; `LTP_02_2026` is one.
- A release without that csv raises and lists its files, so an LTPlus csv isn't accepted
  silently. Supporting LTPlus is a later decision.

**`cache_table(con, query, path)`** returns SQL reading `path`:
- If `path` exists, it returns `read_parquet(path)` and touches nothing else.
- Otherwise it runs `SET force_download = true`, then
  `COPY (query) TO '<path>.part' (FORMAT parquet)`, then `Path.replace` renames the file
  to `path`. The final name never holds a partial file. A leftover `.part` is
  overwritten by the next attempt, so the code deletes nothing.
- **What is cached** is the table as read with miintax's dialect, not the original
  bytes: the same idea as pltax's parquet caches.

**Cache layout:** under `cache_dir`, else `$MIINTAX_CACHE_DIR`, else
`${XDG_CACHE_HOME:-~/.cache}/miintax`:
- `gtdb/r{R}/{bac120_metadata,ar53_metadata,qc_failed}_r{R}.parquet`, each holding
  `read_table`'s output;
- `ltp/{release}.parquet`, in pltax's LTP cache layout (`accession_ltp`,
  `lineage_ltp_species`, `lineage_ltp`, `_unused1`, `_unused2`).

**`load_gtdb_release(con, release, cache_dir=None, base=GTDB_BASE)`** caches the three
GTDB files, then
calls `load_gtdb` on the cached parquet files.

**`load_ltp_release(con, release, cache_dir=None, listing=…, downloads=…)`** resolves
`ltp_release_url`, caches
the csv read (cp1252, with the encoding guard applied while caching), then calls
`load_ltp` on the cached parquet file.

###### `miintax/tree.py`
- `load_tree(con, path)`:
  - Creates `tree` from `read_newick(path)`, with columns `node_index, parent_index,
    name, branch_length, edge_id, is_tip`. `.gz` is allowed.
  - Then calls `check_tree(con, "tree")` and logs the node and tip counts.
- `check_tree(con, table)` raises `ValueError`, naming up to 5 offending nodes, unless:
  - `node_index` is exactly 0…n−1 (the count, min and max agree, and there are no
    duplicates);
  - exactly one root (`parent_index IS NULL`) exists, and it is n−1;
  - every non-root node has `parent_index > node_index`, so children come before parents
    (the bottom-up pass in M5 relies on this);
  - tip names are non-NULL and unique. This is a planned deviation: pltax's `find`
    silently took the first match.

##### Tests (red phase)

Fixture files are written to `tmp_path`; no data files are committed. Each test's
docstring states what behavior it pins and why.

**`tests/test_sources.py`** (unit):
- **`g_accession`:**
  - `RS_GCF_001405615.1` gives `G001405615`;
  - `GB_GCA_020721425.1` and a qc_failed-style `GCA_…` are handled the same way;
  - `foo` gives NULL.
- **`read_table`:**
  - headers `Accession` and `GTDB taxonomy` become `accession` and `gtdb_taxonomy`;
  - a `"`-quoted field containing a tab;
  - a `.tsv.gz` file;
  - a `.parquet` file;
  - numbers stay VARCHAR.
- **`load_gtdb`:**
  - the union of qc_failed and two metadata files, with qc_failed rows first;
  - the subsets `failed`, `archaea` and `bacteria`;
  - an unexpected domain raises and names the accession;
  - a missing column raises and names the source;
  - an HTML file given as metadata raises;
  - `Actinomycetia` is replaced only at its first occurrence and only in qc_failed;
  - `gtdb_raw` keeps the uncorrected string;
  - duplicate ids are kept and logged (checked with `caplog`). This is D12, pinned for
    the faithful port.
- **`load_ltp`**, one test per step:
  - only the first ` Bacteria` is fixed;
  - the species is appended, and the lineage is NULL if the species or the lineage is
    NULL;
  - AJ288899;
  - HQ223108;
  - KF303137 loses its species (`# pltax defect D6: changes in M13`);
  - the encoding guard raises on a 0x93 byte and names the accession;
  - an NBSP (0xA0) is read as U+00A0;
  - an HTML file given as LTP raises;
  - the parquet input gives the same `ltp_raw` and `ltp_lineage` as the csv;
  - `ltp_lineage` has the columns `(id, lineage, lin)`.
- **`load_ncbi`:** with no taxdump, the generated SQL calls the readers with no arguments.
  This is a string-level test of the SQL builder, so it runs no network code.

**`tests/test_releases.py`** (unit; "remote" means a local directory or file standing in
for a base URL):
- `gtdb_release_urls(232)` gives exactly the three real URLs. `base=` changes only the
  base.
- **`ltp_release_url` against a local `releases` JSON** shaped like the real listing,
  including the duplicate `LTP_02_2026`, an LTPlus-only release and the lowercase
  `ltp_12_2020.csv`:
  - `LTP_10_2024` gives `<api>/releases/01_24_2`;
  - `LTP_12_2020` matches despite the case;
  - an unknown release raises and lists the known ids;
  - a duplicated id raises;
  - a release without `{release}.csv` raises and lists its files.
- **`cache_table`:**
  - The first call writes `path` and returns a reader of it.
  - A second call with a query that would fail (pointing at a missing file) still
    succeeds, which shows that the cache is reused.
  - A failing query leaves no file at `path`.
- **Cache root:** `cache_dir`, then `MIINTAX_CACHE_DIR`, then `XDG_CACHE_HOME`, in that
  order (env set with `monkeypatch`).
- **`load_gtdb_release` and `load_ltp_release` end to end** against a local server
  layout:
  - each gives the same tables as `load_gtdb` or `load_ltp` on the same files directly;
  - each writes the documented cache paths.

**`tests/test_tree.py`:**
- **Unit, `check_tree` on hand-built tables:**
  - a valid 7-node tree passes;
  - a gap in the indexes, a child numbered after its parent, two roots, a root that isn't
    n−1, a NULL tip name and duplicate tip names each raise, naming the nodes.
- **miint tier:**
  - `read_newick` on `((a:1,b:2)x:1,(c:1,d:1)y:2)r;` gives the indexes
    a0 b1 x2 c3 d4 y5 r6. That is postorder with siblings in Newick order. It is a
    characterization test: it should pass on arrival, and it pins the order M5 relies
    on.
  - `load_tree` on that file creates `tree` with the read_newick columns.
  - `load_ncbi` on a tiny taxdump directory gives exactly the expected rows. The
    directory holds `nodes.dmp` and `names.dmp` in NCBI's `\t|\t` format, with taxid 1
    (root), 2 (Bacteria, superkingdom) and 1224 (Pseudomonadota, phylum, plus the
    synonym Proteobacteria).

**`tests/test_reference.py`:** `ParityReference.input(name)` resolves the manifest's
`inputs[name].path` against the reference root and checks its sha256. A changed file and
an unlisted name each fail.

**`tests/test_lineage.py`:** `parse_lineages(..., keep=("lineage",))` gives
`(id, lineage, lin)`, and the kept values are unchanged.

**`tests/test_parity_sources.py`** (parity tier):
- `gtdb_lineage` built from inputs `gtdb_qc_failed`, `gtdb_ar53_metadata` and
  `gtdb_bac120_metadata` equals pltax's `components/gtdb_lineage.parquet` on
  `(id, lineage, lin)`, with 1,052,365 rows.
- `ltp_lineage` built from `ltp_csv`, and again from `ltp_parquet`, equals
  `components/ltp_lineage.parquet` on `(id, lineage, lin)`, with 20,286 rows.
- With the miint tier as well:
  - `load_tree` on input `tree` gives 662,539 nodes and 331,270 tips and passes the
    checks;
  - `load_ncbi` on input `ncbi_taxdump` gives 4,121,680 rows.

##### Planned deviations from pltax

- Duplicate tip names are rejected.
- Downloads are cached as parquet in the user's cache directory, not `./local-cache`
  (D15).
- No dated taxdump shortcut, because NCBI's archives are zip files and miint can't read
  them.
- These no-effect steps are not ported (added to D13):
  - `niceify_gtdb`;
  - stripping `s__` from qc_failed's `ncbi_species`;
  - the taxid casts;
  - the column constraint.

**One-off check** (Q17), recorded here rather than tested. Done 2026-11-05, before green,
with the planned dialect written out as `read_csv` options:
- The raw r232 files are in `../gtdb-r232/`, with their sha256 sums in `SHA256SUMS`.
  GTDB publishes no `MD5SUM` there; the file sizes equal the servers' content-lengths.
- Each file equals pltax's parquet cache on (accession, gtdb_taxonomy), row for row, with
  the same column count:
  - qc_failed: 151,024 rows, 26 columns;
  - ar53: 22,343 rows, 113 columns;
  - bac120: 878,998 rows, 113 columns.
- Green repeated the check through `read_table`, with the same result.

#### M3 result

- **Green (2026-11-05):**
  - **Tests:** the unit tier has 115 passed and 14 skipped with their reasons. With both
    variables set, 129 pass in 10 s.
  - **Component parity holds:**
    - `gtdb_lineage` built from the three r232 parquet inputs equals pltax's on
      (id, lineage, lin), all 1,052,365 rows;
    - `ltp_lineage` built from the csv, and from pltax's parquet cache, equals pltax's,
      all 20,286 rows;
    - the reference tree loads and passes `check_tree` (662,539 nodes, 331,270 tips);
    - `ncbi_names` on the reference taxdump has 4,121,680 rows.
  - **Mutation check:** without `"` quoting in the LTP reader, LTP parity fails on 651
    rows. For example, AB107768's lineage keeps its quotes, and its domain becomes NULL.
  - **Live shortcut checks**, run against the real servers with a scratch cache:
    - `load_ltp_release(con, "LTP_10_2024")` takes 2.6 s. Its `ltp_raw` and
      `ltp_lineage` equal those built from the manifest's `ltp_csv`.
    - `load_gtdb_release(con, 232)` takes 146 s the first time, mostly downloading and
      converting 289 MB. Its `gtdb_raw` equals the one built from `../gtdb-r232/`.
    - A second run of both, from the cache, takes 0.5 s.
    - The cache holds every column, as pltax's did; r232's bac120 file is 306 MB.
- **Refactor:**
  - SQL helpers that `lineage.py`, `sources.py` and `tree.py` all used moved to
    `miintax/sql.py`: `literal`, `identifier`, and `sample`, which names the rows at
    fault in an error.
  - CLAUDE.md gains the data locations, the release cache, and the DuckDB 2.0 notes found
    in M3.
- **Deviations from the plan:**
  - **LTP lookup parameters:** `ltp_release_url` and `load_ltp_release` take
    `listing=` and `downloads=` rather than one `api=`. The reason is above.
  - **csv encoding guard:** DuckDB's own; it can name the file but not the accessions.
  - **`ncbi_names_query`:** added so the default-download path is testable without the
    network.
  - **LTP reader sniffing:** `auto_detect = false`, so the dialect is fully explicit.
    With sniffing on, an HTML page failed with a confusing "Error when sniffing file".
    Parity confirms the rows are unchanged.
  - **Row order:** the test checks which rows `gtdb_raw` holds, not their order, because
    DuckDB doesn't promise table order. The union still lists the inputs in pltax's
    order.
  - **Files:** `load_tree` lives in `tree.py`, which §4.3 also gives the search.
- **`/code-review` (medium):** 10 findings, each verified.
  - **Fixed, with tests:**
    - `read_newick` names an unlabeled tip `''`, never NULL, so the unnamed-tip check
      could not fire. `check_tree` now rejects `''` too.
    - Caching reset `force_download` to its default. It now restores the caller's value.
    - A GTDB release that failed to read raised errors that didn't name the release, of
      a different type than the LTP shortcut's. Both now raise `ValueError` naming the
      release.
    - The cache didn't record where a file came from, so a run against a mirror or a
      test directory could reuse another source's files. The source URL (or LTP
      listing) is now stored in the parquet's key-value metadata, and a mismatch is
      refused.
    - `ltp_release_url` matched releases and files in Python and crashed on a file
      without a name. The lookup is now one SQL query over `read_json`, which also
      handles NULL names and compares ids as text.
  - **Fixed without tests,** no behavior change:
    - The domain tag in `load_gtdb`'s subset now comes from `TAGS`.
    - The tests use `miintax.sql.literal` instead of a copy.
  - **Known limitation, not fixed:** a GTDB file given directly as a URL is read twice
    (DESCRIBE, then the load), without `force_download`. The release shortcuts are the
    fast path: one read into the cache.
  - **Decided by the user, fixed with tests:** LTP was read as latin-1, so a release
    with a cp1252-only character (bytes 0x80–0x9F) would fail where pltax read it.
    - It is now read as `windows-1252` through DuckDB's `encodings` extension, which
      installs and loads automatically on 2.0.0.
    - The decoding is exactly pltax's: 0x93 reads as `“`, and an undefined byte such as
      0x81 raises.
    - LTP 10_2024 has no bytes from 0x80 to 0x9F, so parity is unchanged.
    - §4.7 is updated.

### M4: Exact pass (faithful)

*Status: done (2026-11-05); reviewed and approved. Plan: required (the set-based
reformulation and how alternatives are counted).*

- **Goal:** reproduce the exact and NCBI-synonym passes as set operations (Appendix A.3),
  choosing deterministically and counting alternatives.
- **Red tests:**
  - Port `test_ltp_into_gtdb_exact`.
  - New:
    - a label with two parent lineages gives `n_alternatives = 2` (D1, an
      Agathobacter-like fixture);
    - a single synonym match;
    - two synonym matches that are different GTDB taxa give `n_alternatives = 2` (D3, a
      Pseudomonas-like fixture);
    - a polyphyletic label is excluded from the exact pass;
    - the lineage is cut below the matched rank;
    - an exact match beats a synonym match at the same rank, and a more specific rank
      beats either;
    - synonyms use the rank string literally (D14);
    - every GTDB lineage has a domain, which the equivalence argument in A.3 relies on.
- **Exit:**
  - The unit tier is green.
  - Component parity: the LTP state after the exact pass equals pltax's, outside *A*.

#### M4 plan

Approved 2026-11-05.

##### Context

M4 ports pltax's exact pass (`ltp_into_gtdb_exact`, `pltax/pltax/_integrate.py` lines
52–209), which runs in two steps:
- each LTP record is matched to a GTDB lineage by its taxon value, from species up to
  domain;
- where no GTDB taxon matches exactly, it is matched through NCBI synonyms.

pltax runs this as a loop over ranks and picks arbitrarily when there are several
candidates. Those arbitrary picks are defects D1 and D3, and the cause of all 228
unstable ids. miintax computes the same result with set operations, chooses
deterministically, and records `n_alternatives`, so ambiguity is visible.

**State when this plan was written** (2026-11-05):
- branch `miintax` at `06b37bc`, "M3: Sources";
- M0–M3 done and squashed;
- 137 tests pass;
- this plan's first step saves it into DESIGN.md before the context is compacted.

**Spec:** DESIGN.md Appendix A.3 ("Exact pass") and the M4 section; determinism in §4.6;
parity in §5.3; defects D1, D3 and D14 in §3.3.

**Prototype result** (2026-11-05, an in-memory run of exactly the SQL below on pltax's
component tables and the reference taxdump):
- **Lineages:** outside A (the ids with `n_alternatives > 1`), they equal pltax's
  `components/ltp_after_exact.parquet` for all 20,286 LTP records.
- **Rank and method:** they equal pltax's processing messages. The only difference was a
  NULL-versus-`''` artifact for the record with no messages.
- **Assignments:** 18,928 exact, 3 of them ambiguous; 1,354 synonym, 312 of them
  ambiguous; 4 records unassigned.
- **A by rank and method:** |A| = 315, made of 311 genus synonyms, 2 genus exact, 1
  species exact, and 1 species synonym.
- **Unstable ids:** all 228 (`miintax-parity/unstable.primary.ids`) were assigned by
  pltax in the exact pass, and all 228 are in A.
- **Domains:** no GTDB lineage lacks a domain, which the equivalence argument in A.3
  needs.
- **D14:** the 2024-09-13 taxdump has rank `superkingdom`, not `domain`, so domain-level
  synonyms never match. This is pinned.
- **Speed:** the exact pass takes 0.4 s, with 186,062 candidates.

##### Process (unchanged rules; see CLAUDE.md and DESIGN.md §2)

0. **Before compaction** (right after this plan is approved):
   - write this plan into DESIGN.md as "#### M4 plan" under M4, and set the status to
     "plan approved";
   - update memory (`miintax-migration.md`: next is M4 red; the plan is in DESIGN.md);
   - commit `M4 plan: exact pass as set operations`;
   - **stop** so the user can compact.
1. **Red:**
   - write the tests below;
   - check that they fail for the right reason;
   - commit `M4 red: …`;
   - **stop** with a summary (Done / Verified / Problems / Deviations / Next).
2. **Green:**
   - implement;
   - run all tiers and ruff;
   - commit `M4 green: …`;
   - **stop**.
3. **Refactor:**
   - clean up;
   - record the result and deviations in DESIGN.md's M4 section;
   - commit;
   - **stop**.
4. **Review:**
   - run `/code-review medium 06b37bc..HEAD`;
   - verify each finding, and fix with review red/green commits;
   - then the user's review;
   - squash into `M4: Exact pass` with a backup branch `m4-phases-backup`, and the status
     set to done.

Standing rules:
- Prefer DuckDB.
- Never `rm`, and never change an expected test value without permission.
- No DESIGN section markers in code. Defect tags in tests are allowed:
  - `# pltax defect D1: changes in M9`;
  - `# pltax defect D3: changes in M9`;
  - `# pltax defect D14: changes in M13`.
- Test docstrings say what each test pins and why.

##### Files

| File | Change |
|------|--------|
| `miintax/exact.py` | new: `exact_pass(con)` and the SQL for each table below |
| `tests/test_exact.py` | new: unit tier (no miint needed: `ncbi_names` is built by hand) |
| `tests/test_parity_exact.py` | new: parity tier, also marked miint (it needs `load_ncbi`) |
| `DESIGN.md` | §4.4 table contract (`monophyletic`, `ltp_taxa`); the M4 section plan, result and deviations |

Reused:
- `miintax.lineage`: `build_polyphyly`, `taxon_value`, `scrub_below`, `format_gg2`,
  `FIELDS`, `LINEAGE_TYPE`, `parse_lineages`;
- `miintax.constants.RANKS`;
- `miintax.sql`: `literal`, `identifier`, `sample`;
- `miintax.sources.load_ncbi`, in the parity test;
- in tests: `tests/reference.py` (`from_pltax`, `assert_same_rows`), and the `con`,
  `parity_file`, `parity_input` and `miint_extension` fixtures.

##### Design: `miintax/exact.py`

`exact_pass(con)` reads `gtdb_lineage(id, …, lin)`, `ltp_lineage(id, …, lin)` and
`ncbi_names(taxid, name, name_class, rank)`. It creates the following tables, all kept
for inspection.

**Checks first**, each raising `ValueError` naming up to 5 ids via `sample`:
- every GTDB lineage has a domain, which the equivalence argument in A.3 needs;
- LTP ids are unique, since pltax's join validated 1:1.

1. **`polyphyly`**: `build_polyphyly(con, "gtdb_lineage", "polyphyly")`, from M2.
2. **`monophyletic(rank, taxon, lin)`**: for each rank r, the distinct rows of
   `(r, taxon_value(lin, r), scrub_below(lin, r))` over all GTDB rows, keeping rows where
   - the taxon is not NULL, and
   - the taxon is `NOT IN (SELECT taxon FROM polyphyly WHERE rank = r AND is_poly AND
     taxon IS NOT NULL)`.

   This is pltax's `monophyletic_exact`, but keeping every distinct cut lineage rather
   than an arbitrary row per taxon.
3. **`ltp_taxa(id, rank, taxon)`**: `taxon_value(lin, r)` for each LTP record and rank,
   where it is not NULL.
4. **`exact_candidates(id, rank, method, lin, n_alternatives)`**: distinct
   (id, rank, method, lin):
   - `exact`: `ltp_taxa` joined to `monophyletic` on (rank, taxon);
   - `ncbi_synonym`: `ltp_taxa t JOIN ncbi_names a ON a.name = t.taxon AND a.rank =
     t.rank JOIN ncbi_names b ON b.taxid = a.taxid JOIN monophyletic m ON m.rank =
     t.rank AND m.taxon = b.name`.
     - The rank string is used literally, which is D14.
     - All name classes count, and names match case-sensitively, as in pltax.
   - `n_alternatives` is `count(*) OVER (PARTITION BY id, rank, method)`.
   - Every candidate at every rank is kept, which M9's policy work can use.
5. **`exact_assignment(id, rank, method, lin, n_alternatives)`**: per id, the candidates
   at the winning (rank, method).
   - The winner is the most specific rank, and at that rank `exact` before
     `ncbi_synonym`. In SQL: `QUALIFY dense_rank() OVER (PARTITION BY id ORDER BY
     list_position(RANKS, rank) DESC, method = 'ncbi_synonym') = 1`.
   - `lin = first(lin ORDER BY format_gg2(lin), lin)`, so the chosen lineage is the
     candidate whose GG2 string sorts first.
   - `n_alternatives = count(DISTINCT lin)`.
   - Unassigned LTP records have no row.
6. **Logging:** the number assigned per rank and method (as pltax logged per rank), the
   number ambiguous, and the number unassigned.

The rank order comes from `RANKS`; its SQL list literal is built in Python.

**Deviations, recorded in DESIGN.md at refactor:**
- **The choice among alternatives** is "first by GG2 string, then struct". §4.6's
  wording was "smallest lineage struct". This only affects ids in A, and M9 replaces it.
- **`n_alternatives` counts distinct cut structs.** This is conservative: it can count
  differences the output doesn't show, such as an infraspecific epithet.
- **New intermediate tables** `monophyletic` and `ltp_taxa`, added to §4.4.

##### Tests

**`tests/test_exact.py`** (unit tier):

Helpers:
- `gtdb_lineage` and `ltp_lineage` are built with `parse_lineages` from
  `(id, lineage string)`;
- `ncbi_names` is built by hand: `CREATE TABLE ncbi_names (taxid BIGINT, name VARCHAR,
  name_class VARCHAR, rank VARCHAR)` plus rows;
- `assignment(con)` returns `{id: (rank, method, lin, n_alternatives)}`.

Each test's docstring says what it pins.
- **Port of pltax's `test_ltp_into_gtdb_exact`**, with fixtures from
  `pltax/pltax/tests/test_integrate.py` `setUp`, written as untagged lineage strings:
  - LTP:
    - LA `dA;pA;cA;oA;fA;gA;gA sA`
    - LB `dA;pB;cB;oB;fB;gB;gB sB`
    - LC `…;fB;gC;gC sC`
    - LD `…;fB;gC;gC sD`
    - LE `…;oB;fX;gX;gX sX`
  - GTDB:
    - GA `dA;pXA;cA;oA;fA;gA;gA sA`
    - GB `dA;pXB;cB;oB;fB;gB_A;gB_A sB`
    - GC `…;fB;gC;gC sC_A`
    - GD `…;gC;gC sC_B`
    - GE `…;gC;gC sC_C`
  - Expected (pltax's expected structs):
    - LA: species `gA sA` under `pXA`;
    - LB: species, with genus `gB` and genus suffix `A` kept;
    - LC and LD: genus `gC`, species NULL;
    - LE: order `oB`, family and below NULL.
  - All of these have method `exact`.
- **The lineage is cut below the matched rank:** every rank below it and its suffix are
  NULL; the matched rank's suffix is kept.
- **A polyphyletic label is excluded from the exact pass:** GTDB `gX` and `gX_A` make an
  LTP `gX` match at family instead.
- **D1** (`# pltax defect D1: changes in M9`): an Agathobacter-like case. GTDB has the
  same species under `p__Bacillota` and under `p__Bacillota_A`. The LTP species gets
  `n_alternatives = 2`, and `lin` is the alternative whose GG2 string sorts first.
- **Counting:** two GTDB genomes with the same genus but different species give a
  genus-level match with `n_alternatives = 1`, because cut lineages are compared.
- **A single synonym match:** an LTP genus absent from GTDB, whose NCBI taxon has a
  synonym that is a monophyletic GTDB genus, gets `ncbi_synonym` at genus, with 1
  alternative.
- **D3** (`# pltax defect D3: changes in M9`): a Pseudomonas-like case.
  - LTP genus `Pseudomonas` is polyphyletic in GTDB (`Pseudomonas` and `Pseudomonas_E`).
  - Its NCBI taxon's names include `Chryseomonas` and `Serpens`, both monophyletic GTDB
    genera.
  - Result: `ncbi_synonym` at genus, `n_alternatives = 2`.
- **Precedence:**
  - At one rank where both an exact and a synonym candidate exist, `exact` wins.
  - A synonym at species beats an exact match at genus.
- **D14** (`# pltax defect D14: changes in M13`): an NCBI domain taxon with rank
  `superkingdom`, whose synonym is the GTDB domain. An LTP record matching only at domain
  through that synonym stays unassigned, because the rank string `domain` is compared
  literally.
- **Synonyms of any name class count:** the LTP name is an NCBI `synonym` and the GTDB
  name is the `scientific name`, as pltax used every class.
- **NULL never matches:** an LTP record without a genus or species can't match there.
- **Unassigned records** have no row in `exact_assignment`.
- **Every candidate is kept:** `exact_candidates` holds candidates at all ranks, each
  with its own `n_alternatives`.
- **Checks:**
  - a GTDB row without a domain makes `exact_pass` raise, naming its id;
  - a duplicated LTP id raises.

**`tests/test_parity_exact.py`** (parity and miint tiers, since it needs `load_ncbi`):
- **Setup:**
  - `gtdb_lineage` and `ltp_lineage` from pltax's components
    (`components/gtdb_lineage.parquet`, `components/ltp_lineage.parquet`), as
    `accession_greengenes2 AS id` with `from_pltax(...) AS lin`, which isolates M4 from
    M3;
  - `load_ncbi(con, parity_input("ncbi_taxdump"))`;
  - `exact_pass(con)`.
- **Comparison** with `components/ltp_after_exact.parquet`:
  - pltax's struct is mapped to NULL when its domain is NULL (unassigned);
  - rank and method are taken from the last processing message:
    `nullif(regexp_extract(msg, 'Exact (\w+) match', 1), '')`, and the "using the same
    NCBI tax ID" suffix means `ncbi_synonym`. Some records have "Unable to determine
    NCBI tax ID" first, so only the last message counts;
  - NULL means unassigned, on both sides;
  - `assert_same_rows` over (id, lin, rank, method) for ids not in A.
- **Unstable ids:** every id in `unstable.primary.ids` that pltax assigned in the exact
  pass (all 228) has `n_alternatives > 1`.

##### Verification

```bash
PY=~/miniconda3/envs/miintax/bin/python
cd /Users/dtmcdonald/ResearchWork/2023/2023.07.31-new-gg2-taxonomy
$PY -m pytest -p no:cacheprovider -q --rootdir pltax -c pltax/pyproject.toml pltax/tests   # unit
MIINTAX_PARITY_DIR=$PWD/miintax-parity \
MIINT_EXTENSION=/Users/dtmcdonald/ResearchWork/software/duckdb-miint/build/release/extension/miint/miint.duckdb_extension \
  $PY -m pytest -p no:cacheprovider -q --rootdir pltax -c pltax/pyproject.toml pltax/tests  # all tiers
cd pltax && ~/miniconda3/envs/miintax/bin/ruff check . && ~/miniconda3/envs/miintax/bin/ruff format --check .
```
- **Mutation checks**, run during green:
  - making synonyms win over exact matches at the same rank must break parity;
  - dropping the polyphyly exclusion must break parity.
- **Expected counts**, recorded in DESIGN.md:
  - 20,282 assigned and 4 unassigned;
  - |A| = 315;
  - all 228 unstable ids are in A.

#### M4 result

- **Red (2026-11-05):** 26 tests, 24 in `tests/test_exact.py` (unit tier) and 2 in
  `tests/test_parity_exact.py` (parity and miint tiers). Both files failed only on the
  missing module. With a stand-in `exact_pass` that did nothing, each test failed at its
  own assertion, so the parity setup was shown to work before green.
- **Green:**
  - **Tests:** 163 pass on all tiers in about 19 s. The unit tier has 146 passed and 17
    skipped with their reasons.
  - **Component parity holds.** Outside the 315 ambiguous records, every LTP record gets
    the lineage, rank and method pltax gave it in `ltp_after_exact`. All 228 unstable ids
    are ambiguous.
  - **Counts** match pltax's processing messages for every rank and method:
    - 18,928 exact (3 ambiguous) and 1,354 synonym (312 ambiguous);
    - 4 unassigned;
    - *A* by rank and method: 311 genus synonym, 2 genus exact, 1 species exact,
      1 species synonym.
  - **Mutation checks:** letting a synonym beat an exact match at the same rank, or
    dropping the polyphyly exclusion, each fail both parity tests, and the unit tests
    aimed at them.
  - **Speed:** 0.34 s on the full inputs, with 239,481 `monophyletic` rows, 141,719
    `ltp_taxa` rows and 186,062 candidates.
- **Refactor:**
  - `lineage.each_rank` builds the per-rank `UNION ALL` for `build_polyphyly` and the
    exact pass.
  - §4.4, §4.6 and A.3 now describe what was built.
  - CLAUDE.md notes that `con.sql()` fails while an `execute()` result is unfinished.
- **Finding:** checking the exact pass against GTDB's classification of the same type
  strains found D16, and showed that D3 starts from genera GTDB has split (§3.4). Q11
  has a proposal for M9.
- **Deviations from the plan:**
  - **Choice among alternatives:** by GG2 string, then struct, where §4.6 said "the
    smallest lineage struct". This affects only ids in *A*, and M9 replaces it.
  - **`n_alternatives` counts distinct cut structs,** so a difference the output doesn't
    show, such as an infraspecific epithet, still counts. A test pins this.
  - **New tables:** `monophyletic` and `ltp_taxa` (§4.4).
  - **Cut-below test:** it checks that the suffixes above the matched rank are kept and
    everything below is NULL. The plan said the matched rank's own suffix is kept, which
    the exact pass can't show outside one species-level quirk: a label with a suffix is
    polyphyletic, so it is never matched.
  - **Extra tests:**
    - two lineages that format the same still count as two alternatives;
    - names match case-sensitively;
    - the tables keep their columns;
    - D14's test also runs with the rank named `domain`, to show the rank string decides.
  - **Pinned counts:** the parity tests pin the counts above, as well as DESIGN.md.
  - **Error messages:** `gtdb_lineage: lineages without a domain: <ids>` and
    `ltp_lineage: duplicate ids: <ids>`.
  - **Parity setup:** each parity test loads the taxdump itself, about 4 s each. Sharing
    it would need module-scoped versions of the tier fixtures in `conftest.py`.
- **`/code-review` (medium):** 6 findings, each verified against the code and the
  reference data.
  - **Fixed, with tests:**
    - The synonym path reached a record's own name, so `exact_candidates` listed every
      exact match a second time as `ncbi_synonym`: 79,435 of 186,062 rows on the
      reference. The record's own name is now left out; `exact_candidates` has 106,627
      rows. Assignments and parity are unchanged. One expected value in
      `test_every_candidate_is_kept` changed, with the user's permission.
    - pltax took a taxon's other names only at the rank being matched; the port took
      them at any rank. `load_ncbi` gives every name its node's rank, so the reference
      can't show a difference (no taxid has two ranks), but the filter now matches
      pltax.
    - An LTP record without an id was accepted, where pltax's join dropped it silently.
      It is now refused.
  - **Fixed without a test,** no behavior change: `exact_assignment` takes
    `n_alternatives` from `exact_candidates` instead of counting again.
  - **Documented, not changed:** species polyphyly is keyed on the whole epithet but
    species are matched on its first token. This is faithful to pltax and can't happen
    with GTDB data (A.3).
  - **Dismissed:** computing each rank's position per row is cheap (the pass takes
    0.32 s), and a precomputed column would change the tables' contract.

### M5: split into M5a and M5b (2026-11-05)

M5 was "Polyphyletic pass". While answering its questions, two decisions changed it:
- **miint is a core dependency.** Tests that need it must never be skipped.
- **The tree search waits for miint.** miint has no nearest-tip search (its `NewickTree`
  has the building blocks, but nothing for this). Rather than port pltax's search, the
  pass waits for miint's `tree_nearest_tip`. The request is in
  `../miint-feature-request.md`, with the other gaps found so far: SQL access to LCA and
  distances, the `read_newick` numbering contract, GTDB readers, splitting GTDB labels,
  and rank normalization.

On 2026-11-10 the miint team shipped six of the seven requests, including
`tree_nearest_tip` and the GTDB readers. M5b went ahead.

### M5a: miint is required

*Status: done (2026-11-10); reviewed and approved. Plan: required. The approved plan
is below.*

- **Goal:** every connection, in code and in tests, has miint. A missing or unloadable
  miint stops the test run with the reason; it is never a skip.
- **Loading** (`miintax.db.connect`, §4.2):
  - **Unsigned extensions are allowed on every connection,** because the published
    builds are unsigned. Remove this once miint is signed.
  - **A local build:** `extension=` or `MIINT_EXTENSION` loads it as before, with the
    build-stamp check.
  - **Otherwise,** `INSTALL miint FROM` the repository, retried as `FORCE INSTALL` on any
    install error, then `LOAD`.
    - The repository is `MIINT_REPOSITORY`, or else `https://ftp.microbio.me/pub/miint`,
      as micov does (`~/ResearchWork/software/micov/micov/_miint.py`).
    - It serves `v2.0.0/` builds for linux_amd64, linux_arm64 and osx_arm64.
    - The download happens once; DuckDB caches it in `~/.duckdb/extensions/`.
  - **A capability check:** `read_newick`, `read_ncbi_taxdump` and
    `read_ncbi_taxdump_names` must resolve, or the error names the missing ones.
  - **Errors** name the source, the DuckDB version and platform, and the override.
    Nothing falls back.
- **Tests:**
  - the `con` fixture opens `connect()`;
  - `pytest_configure` calls `require_miint()`, which turns a failure into
    `pytest.UsageError`;
  - the `miint` tier, its fixture, its marker and every `@pytest.mark.miint` go, and the
    tests that used them use `con`;
  - the parity tiers stay skippable, with a reason.
- **Red tests** (no network):
  - `con` has `read_newick`;
  - `require_miint()` raises `UsageError` with the reason;
  - the repository default and its `MIINT_REPOSITORY` override;
  - the capability check names missing functions;
  - `allow_unsigned_extensions` is on;
  - the converted tests use `con`;
  - `test_db.py`'s "no path and no MIINT_EXTENSION" test changes, with the user's
    permission: that case now installs from the repository. Its new form points
    `MIINT_REPOSITORY` at an empty local directory and expects an error naming it.
- **One-off live check,** recorded here as M3's were: with `MIINT_EXTENSION` unset, the
  published v2.0.0 build installs, and the whole suite passes against it.
- **Docs:**
  - CLAUDE.md: the commands no longer need `MIINT_EXTENSION`.
  - §5.1: no miint tier. The unit-tier budget becomes 15 s, since loading miint costs
    43 ms per test, about 7 s in all.
- **Process:** red, green, refactor, `/code-review medium`, the user's review, then the
  squash into `M5a: miint is required`, with the backup branch `m5a-phases-backup`.

#### M5a result

- **Red (2026-11-05):**
  - 9 tests switched to `con` and failed because `con` had no miint:
    - `test_tree.py`: 4;
    - `test_sources.py`: 1;
    - `test_db.py`: 1;
    - `test_parity_sources.py`: 2;
    - the fixture in `test_parity_exact.py`.
  - 10 new tests, 8 in `test_db.py` and 2 in the new `test_conftest.py`. Both files
    failed only on names that didn't exist yet.
  - With permission, one of the new tests replaces "no path and no `MIINT_EXTENSION`
    raises `ValueError`".
- **Green:**
  - **Tests:** 175 pass on all tiers, on both builds:
    - the local build (miint `07573d93db`): 25.6 s;
    - the published build: 23.6 s.

    The unit tier has 164 passed and 11 parity tests skipped with their reason. It takes
    6.5 s on the published build and 8.5 s on the local one, whose build-stamp retry
    connects twice.
  - **Live check:** with `MIINT_EXTENSION` unset, `connect()` installed the published
    v2.0.0 build (miint `163ad0ca59`) from microbio.me in 3.8 s. Later connections take
    41 ms. `UPDATE EXTENSIONS (miint)` reports `NO_UPDATE_AVAILABLE`.
  - **Failures:**
    - `MIINT_EXTENSION=/nonexistent` stops pytest before collection, with the reason and
      exit code 4. `pytest --help` still works.
    - A bad `MIINT_REPOSITORY` raises `MiintUnavailable` and leaves the cached build in
      place. This was checked with HOME pointed at a copy of the cache.
- **Refactor:**
  - the conftest has its one remaining tier, parity;
  - `_install` builds its `INSTALL` statement once;
  - a test docstring no longer names a milestone.
- **Review** (`/code-review medium`, 2026-11-10): 10 findings.
  - **Fixed, with 3 tests:**
    - when `INSTALL` and the `FORCE INSTALL` retry both fail, both errors are reported;
    - `ExtensionVersionMismatch` is a `MiintUnavailable`;
    - a guard test checks that the miint functions miintax's code calls are exactly
      `MIINT_FUNCTIONS`.
  - **Documented:**
    - a missing local file raises `FileNotFoundError`;
    - the capability check matches names, not signatures;
    - CLAUDE.md: installing miint on the first run is the one time tests use the
      network.
  - **Dismissed:**
    - **`FORCE INSTALL` replaces a cached miint from another origin.** This is micov's
      approved behavior, and local development loads a file through `MIINT_EXTENSION`,
      which never touches the cache.
    - **miint isn't pinned.** That is Q14 (M14). The 2026-11-10 closing note from the
      miint team makes `read_newick`'s numbering a documented contract.
    - **Every test pays for a full `connect()`.** The unit tier takes 7 s, inside the
      15 s budget. The local build's second connection goes away once it is built
      with `DUCKDB_VERSION=v2.0.0`.
    - **The run needs miint even for tests that don't use it.** That is by design:
      miint is required.
    - **A test computes DuckDB's version and platform independently of
      `_duckdb_build`.** That independence is the point of the test.
  - **After the fixes:** 178 pass on all tiers on either build, and the unit tier has
    167 passed and 11 skipped.
- **Deviations from the plan:**
  - **The miint check runs in `pytest_sessionstart`,** not `pytest_configure`. It stops
    the run the same way, but `pytest --help` doesn't need miint.
  - **Extra tests:**
    - an empty `MIINT_EXTENSION` counts as unset;
    - a file that isn't a miint build fails with `MiintUnavailable`, naming it.
  - **The repository tests point HOME at an empty directory.** DuckDB caches extensions
    under HOME, so these tests neither read nor change the user's cache, and use no
    network.
  - **Error types:**
    - a missing local file still raises `FileNotFoundError`;
    - a build for another DuckDB commit still raises `ExtensionVersionMismatch`;
    - every other failure raises `MiintUnavailable`.
  - **Plain `duckdb.connect()` stays** in two places:
    - tests that compare two connections' tables from DuckDB-only code
      (`test_releases.py`, and the parquet-cache test in `test_sources.py`);
    - `miintax.db`, which reads DuckDB's own version.
  - **The live check installed the published miint** into the user's
    `~/.duckdb/extensions`. Runs without `MIINT_EXTENSION` use it from then on.

### M5b: Polyphyletic pass

*Status: done (2026-11-10); reviewed and approved. Plan: required. The approved plan is
below, each part followed by its result, then the review.*

- **Goal:**
  - the polyphyletic pass, built on miint's `tree_nearest_tip`, under the agreement rule;
  - the final LTP state, `ltp_assignment`;
  - GTDB read through miint's `read_gtdb_metadata` and `read_gtdb_qc_failed`.
- **Decided (2026-11-10):**
  - **Q18:** "pltax is not necessarily correct"; do what is most correct and justifiable.
    After the prototype (§3.5), the user chose **the name and the tree must agree**. This
    replaces the faithful port for this pass, and M12 folds into M5b.
  - **pltax's `LC_to_GE` test** may expect miint's answer instead of GD, its D5 answer.
  - **The GTDB readers** fold into M5b, as Part 2.
  - `ltp_assignment` is built here, moved from M6.
- **Decided in review (2026-11-10):**
  - a synonym match above species doesn't resolve its own rank (§3.5);
  - ties stay with miint's rule, the smallest name, documented: on the reference it
    decides no placement.

#### M5b Part 1: the polyphyletic pass

**`miintax/phylo.py`, `phylo_pass(con)`.** It reads `gtdb_lineage`, `ltp_lineage`,
`polyphyly`, `exact_assignment` and `tree`. It reuses `taxon_value`, `scrub_below`,
`format_gg2` and `each_rank` from `miintax.lineage`, in the style of `miintax.exact`.

1. **One search.** `nearest_genome(id, gtdb_id, distance, n_tied, lca_index)` comes from
   `tree_nearest_tip('tree', <GTDB ids that are tips>, <LTP ids that are tips>,
   scope := 'clade')`. Each LTP tip's nearest GTDB genome lies in the smallest clade that
   holds any GTDB genome. Ties go to the smallest name, and `n_tied` is kept.
2. **Per rank, from species up** (the order matters; built without a loop, see the
   result):
   1. **Resolved:** ids whose `exact_assignment.lin` has the rank set, plus earlier
      placements. Changed in review: a synonym match above species doesn't resolve its
      own rank.
   2. **Candidates:** pltax's rule. An unresolved record is a candidate when its taxon
      (`taxon_value`) equals a polyphyletic label at the rank that at least one GTDB tree
      tip carries.
   3. **Accepted** when the nearest genome's taxon at the rank equals the record's. A
      genome without a label there, a candidate that isn't a tip, and a genome with
      another label are all not accepted.
   4. **Lineage:** `scrub_below(genome lin, rank)`.
   5. **`n_alternatives`:** the distinct cut lineages among GTDB tips that carry the
      record's label below `lca_index`, found with `tree_ancestors` restricted to those
      tips. It covers mixed clades and D12. Among equal choices, the one whose GG2 string
      sorts first is taken.
3. **`ltp_assignment(id, lin, method, rank, n_alternatives, matched_gtdb_id)`:** the
   phylogenetic placement, else the exact or synonym match, else NULLs.
4. **Logging per rank:** candidates, not tips, accepted, conflicts, ambiguous; also the
   tied searches and the time.

**Tables:** `nearest_genome`, `phylo_candidates`, `phylo_assignment` and `ltp_assignment`
(§4.4).

**`MIINT_FUNCTIONS`** gains `tree_nearest_tip` and `tree_ancestors`.

**Red tests, `tests/test_phylo.py`** (small Newick files):
- **pltax's two placement tests, ported**, on its tree:
  - `LC_to_GD` gives `gC sC_B`;
  - `LC_to_GE` gives `gC sC_C`, where pltax expected `sC_B` because of D5.
  - Both have `n_alternatives` 2. LA, LB, LD and LE get pltax's expected lineages.
- **Agreement:**
  - a conflict isn't placed: the record keeps its exact match and gets a row with
    `accepted = false`;
  - a conflict at species with agreement at genus gives a genus placement;
  - a nearest genome with an unrelated label that isn't polyphyletic is a conflict;
  - a nearest genome without a label at the rank is a conflict.
- **The smallest enclosing clade beats a nearer genome outside it.**
- **Mixed clades:** `n_alternatives` counts the pieces, and a single piece gives 1.
- **Resolution:**
  - an exact species match blocks the record at species;
  - an exact genus match still allows a species placement;
  - ranks run in order.
- **Candidates:**
  - a candidate that isn't a tip is counted and not placed;
  - a label carried only by genomes outside the tree makes no candidates.
- **D12:** a genome with two GTDB rows.
- **Ties:** `n_tied` is kept.
- **`ltp_assignment`:** its precedence, and the four tables' columns.

**Red tests, `tests/test_parity_phylo.py`:**
- outside *A*, every record is in exactly one of §3.5's four categories, with the counts
  pinned;
- the per-rank counts, and the totals by method, are pinned (prototype: exact 17,212,
  ncbi_synonym 1,258, phylogenetic 1,812, unassigned 4);
- agreement with type strains is pinned (prototype: 1,056 of 1,194). The type-strain
  columns come from `read_gtdb_metadata(source := '../gtdb-r232')`, checked against its
  `SHA256SUMS`.

**Mutation checks at green:**
- no agreement check;
- searching by label;
- `scope := 'path'`;
- exact matches not treated as resolved.

#### M5b Part 1 result

- **Red (2026-11-10):**
  - 16 tests in `tests/test_phylo.py` and 4 in `tests/test_parity_phylo.py`. Both files
    failed only on the missing module. With a stand-in `phylo_pass` that raised, all 20
    failed at it, so their setup was shown to work before green.
  - Two pins checked against pltax's data already at red: 17,097 records have a
    type-strain genome, and pltax's placements agree with them for 1,055 of 1,453.
  - `ParityReference.directory()` and the `parity_directory` fixture check
    `../gtdb-r232/` against its `SHA256SUMS`: exactly the files it lists, each matching,
    hidden files aside. 5 tests.
- **Green:**
  - **Tests:** 203 pass on all tiers. The unit tier has 188 passed and 15 skipped, in
    8.8 s. Both pass with the local miint build too.
  - **Parity:** every count pinned from the prototype held on the first run (§3.5):
    - against pltax, outside *A*: 19,409 the same, 481 where the tree conflicts with the
      name, 71 placed at another rank, 10 in another piece, and nothing else;
    - per rank (candidates, placed, conflicts, not in the tree, mixed clades): species
      859, 747, 80, 32, 12; genus 1,724, 992, 591, 141, 24; family 90, 29, 42, 19, 0;
      class 53, 39, 2, 12, 0; phylum 18, 5, 1, 12, 0;
    - by method: exact 17,212, ncbi_synonym 1,258, phylogenetic 1,812, unassigned 4;
    - 17,623 searches, 51 of them tied;
    - type strains: 1,056 of 1,194 placements agree, against pltax's 1,055 of 1,453.
  - **Speed:** the pass takes 0.19 s on the reference inputs, and loading the tree
    0.17 s.
  - **Mutation checks:** each mutant fails the unit tests aimed at it, and the parity
    tier:
    - no agreement check: the conflict tests;
    - searching by label: the conflict, tie and tables tests;
    - `scope := 'path'`: the smallest-clade test;
    - exact matches not resolving: pltax's tests and the exact-species test;
    - placements not resolving: the rank-order test;
    - the lineage taken from any genome in the clade: the tie test and pltax's GE
      case.
  - **Ties:** miint gives a tie to the smallest name, which could decide a placement if
    the tied genomes disagreed on the label. Enumerated from `tree_node_depths`' root
    distances (the count matches `n_tied` for all 51), 8 tied searches belong to
    candidates, and in none of them do the tied genomes disagree. On the reference, the
    tie rule decides no placement.
- **Refactor:**
  - `lineage.RANK_LIST` replaces three copies of the SQL rank list;
  - pltax's test records and the `lin` and `tables` builders moved from `test_exact.py`
    to `tests/pass_inputs.py`, which `test_phylo.py` shares;
  - the tree's docstrings no longer mention a bottom-up search: `read_newick`'s
    numbering is a contract miint documents, and `check_tree` checks it;
  - §4.3, §4.4, §4.8 and D12 describe what was built.
- **Deviations from the plan:**
  - **No loop over ranks.** A record's acceptance depends only on its own nearest
    genome, not on other records as in pltax, so the order reduces to one rule: a
    record's candidacies stop at the most specific rank where it is placed.
    `phylo_candidates` is one statement, and a test and a mutant pin the rule.
  - **New table:** `gtdb_tip_taxa`. The inputs to miint's functions are views (§4.4).
  - **Choices the plan left open,** pinned by tests:
    - `phylo_candidates` has one row per rank and record, with `gtdb_id` and
      `gtdb_taxon` NULL for a record outside the tree;
    - a genome with several GTDB rows carries the record's taxon if any row does, and
      the placement takes, of those rows, the one whose GG2 string sorts first.
  - **Extra pins:** the 17,097 records covered, pltax's agreement and the tied
    searches.
  - **Not tested separately:** an exact genus match leaving the species open, which
    pltax's ported tests show (LC).

#### M5b Part 2: GTDB read through miint

**Measured (2026-11-10, miint `445de8fa0e`):** `read_gtdb_metadata` and
`read_gtdb_qc_failed` on `../gtdb-r232/`, then miintax's existing steps, give pltax's
`gtdb_lineage` exactly: 1,052,365 rows in 5.1 s. miint's `domain` column agrees with every
metadata row's `d__`.

- **`load_gtdb(con, metadata, qc_failed=None)`** keeps its signature, and reads each
  source with miint's readers. A source may be a file, a URL, or a release directory. The
  checks and the Actinomycetia fix stay. GTDB no longer goes through `read_table`.
- **`load_gtdb_release`** uses `release := …`:
  - `miint_gtdb_url` is set from `base`, and `miint_gtdb_cache_dir` from
    `cache_root(cache_dir) / 'gtdb'`;
  - both settings are restored afterwards.

  `gtdb_release_urls` goes. LTP's cache stays.
- **`MIINT_FUNCTIONS`** gains both readers.
- **Parity:** the GTDB parity test reads `../gtdb-r232/` (checked against `SHA256SUMS`),
  not pltax's parquet caches. Its expected rows don't change.
- **Tests** point miint's GTDB settings at `tmp_path`, and fixtures take GTDB's file
  names.
- **Expected values that change, approved with the plan:**
  - `test_an_html_page_given_as_metadata_raises` matches the new file name;
  - `test_gtdb_release_urls` is removed;
  - `test_load_gtdb_release_reads_like_load_gtdb_and_caches` checks miint's cache layout;
  - `test_a_cache_written_from_another_gtdb_source_is_refused` is removed. miint trusts a
    complete cached file, so this safeguard is lost.

#### M5b Part 2 result

- **Decided during red (2026-11-10):**
  - **miint downloads a GTDB release only over HTTP(S).** A local directory as
    `miint_gtdb_url` fails ("Could not resolve hostname"), and so does `file://`
    ("Unsupported protocol"). The user chose to serve the test directory on the loopback
    interface, with Python's `http.server`.
  - **`test_a_missing_column_raises`'** file and match follow GTDB's file names, with
    the user's permission: miint refuses a metadata file not named `bac120_*` or
    `ar53_*`.
  - `check_tree`'s numbering checks stay.
- **Red:**
  - new tests:
    - a metadata file not named for a domain fails, naming it;
    - a release directory reads like its files;
    - miint's two settings are restored after a read, and after a failure;
    - `GTDB_BASE` is GTDB's server, which is also miint's default;
  - the four approved changes, and the GTDB parity test reading `../gtdb-r232/`;
  - four tests failed for the intended reasons. The settings and `GTDB_BASE` tests
    passed already, since the code before never touched miint's settings.
- **Green:**
  - `load_gtdb` and `load_gtdb_release` share one loader of miint reader calls
    (`source :=` or `release :=`). `subset` still comes from the taxonomy's domain.
  - **Tests:** 206 pass on all tiers, on both miint builds. The unit tier takes 10.2 s,
    up from 8.6 s, for the release tests' downloads.
  - **Parity:** the raw r232 release directory gives pltax's `gtdb_lineage` exactly,
    1,052,365 rows, in 5.8 s.
  - **Mutation checks:** restoring the settings only on success, never restoring them,
    caching outside `gtdb/`, and reading qc_failed as metadata each fail the tests aimed
    at them.
  - No live download from GTDB was run. miint documents the URL layout, and the
    loopback tests cover the rest.
- **Refactor:**
  - **Removed, with the user's agreement:** `read_table` and its 5 tests. Nothing read
    GTDB through it any more, and LTP never did. Its tests pinned the dialect GTDB was
    read with before miint took it over. The two cache tests that used it build their
    query in plain SQL.
  - CLAUDE.md and §4.7 describe the new cache layout, the GTDB inputs and the loopback
    tests.
- **Deviations from the plan:**
  - the release tests use a loopback server, not a local directory (above);
  - one more expected value changed with permission (above);
  - **GTDB inputs can't be parquet any more** (§4.7). The plan implied it, but didn't
    say so.

#### M5b review

`/code-review medium` on `fc39e85..HEAD` (2026-11-10): 9 findings, each checked against
the code, miint and the reference data.
- **Fixed, with tests:**
  - **A genus synonym blocked the tree.** A synonym match at a rank kept the record out
    of the polyphyletic pass there, as in pltax. Measured against type strains (§3.5),
    the user decided that a synonym match above species leaves its rank to the tree.
    Two tests; a mutant that frees species synonyms too fails the species-synonym
    test. With permission, the parity pins change:
    - by method: ncbi_synonym 1,258 → 1,234, phylogenetic 1,812 → 1,836;
    - genus (candidates, placed, conflicts, not in the tree, mixed): 1,724, 992, 591,
      141, 24 → 2,065, 1,016, 822, 227, 24;
    - against pltax, outside *A*: same 19,409 → 19,392, and a fifth category, the tree
      replaces a genus synonym, 17. The other 7 of the 24, Pseudomonas 5 and
      Roseateles 2, are in *A*, whose synonym matches were ambiguous;
    - type strains: 1,056 of 1,194 → 1,066 of 1,205.
  - **A failed release named itself twice** in nested messages. The release's error is
    no longer wrapped again. One test.
- **Documented:** **ties** go to the smallest name, so tied genomes that disagree on the
  label would be decided by name. On the reference no tied search mixes labels (Part 1
  result). The user chose to document it.
- **Dismissed, with evidence:**
  - **a cache shared between GTDB mirrors isn't refused:** the safeguard loss approved
    with the plan (§4.7);
  - **restoring miint's settings with SET rather than RESET:** in DuckDB 2.0, `RESET
    SESSION` of an extension option also leaves a session value, so it restores
    nothing more, and neither setting can be NULL;
  - **SET leaking to other connections:** a plain SET of either option is per
    connection, checked with two cursors on one database;
  - **`tree_ancestors`' intermediate:** 207,571 rows from 4,108 label tips, in 0.03 s;
  - **a NULL lineage in `phylo_assignment`:** impossible, since an accepted genome
    carries the label, so it is among the clade's pieces;
  - **hidden files in a release directory:** miint ignores `._bac120_…`, and a second
    real metadata file is an error.
- **After the fixes:** 204 pass on all tiers; the unit tier has 189 passed and 15
  skipped.

**Not in M5b:**
- moving label parsing to `gtdb_label`, which splits all 247,374 r232 labels as miintax
  does;
- `lineage_rank`, which is M13 (D14).

**Process:**
- Part 1 red, green and refactor, then Part 2 red, green and refactor, each committed with
  a stop;
- `/code-review medium` and the user's review;
- the squash into `M5b: Polyphyletic pass`, with the backup branch `m5b-phases-backup`.

### M6: Outputs, CLI, end-to-end parity

*Status: done (2026-11-10); reviewed and approved. Plan: required (output contract,
CLI). The approved plan is below, followed by the result and the review.*

- **Goal:** produce the primary and secondary tables and TSVs, the provenance table and
  `miintax build`, and meet the parity definition in §5.3.
- **Red tests:**
  - Secondary fill, with an AB245375-like fixture.
  - Primary combines LTP and GTDB and is restricted to tree tips.
  - The exact TSV byte format.
  - Taxonomy tables in the miint schema.
  - CLI argument errors.
  - The end-to-end parity test.
- **Exit:**
  - Parity holds with zero unexplained differences.
  - Runtime and memory recorded; pltax took 56–76 s and 4.2–4.5 GB.
- **Decided (2026-11-10):**
  - **Q7:** the taxonomy tables' `lineage` is GG2's `d__X; p__Y; …`, from `format_gg2`,
    the string the TSVs carry.
  - **Q8:** `miintax build` writes the two TSVs and keeps the database, by default
    `<prefix>.duckdb`, with every stage, the taxonomy tables and provenance.
    `--database :memory:` keeps nothing. No parquet.
  - **Q9:** the internal base-plus-suffix struct stays through M7.
  - **Parity:** *P* is excluded and *A* widened (§5.3).
- **Decided in green (2026-11-10):** `build()` lives in `miintax/pipeline.py`, not
  `build.py`. Exporting `build` from `miintax` would otherwise hide the module
  `miintax.build` behind the function of the same name.

#### M6 plan

##### Measured by a prototype

In memory, on the reference inputs: the raw `../gtdb-r232/` directory, `ltp_csv`,
`ncbi_taxdump` and the tree, through `load_gtdb`, `load_ltp`, `load_ncbi`, `load_tree`,
`exact_pass`, `phylo_pass` and the outputs below.
- **Cost:** 10.4 s and a 2.95 GB peak RSS (`/usr/bin/time -l`), against pltax's 56–76 s
  and 4.2–4.5 GB.
- **Parity:** the numbers in §5.3.
- **Order:** DuckDB's `ORDER BY lineage, id` equals a byte sort. ref1 is byte-sorted by
  lineage only; within tied lineages its order differs from id order on 8,653 primary
  and 48 secondary lines (D10).
- **ref1's format:** `id\tlineage\n`, with no header, no quotes and a final newline;
  12,002 GTDB lines and 17,623 LTP lines, which matches the 17,623 LTP records in the
  tree.

##### `miintax/output.py`

- **`build_outputs(con)`** reads `ltp_assignment`, `gtdb_lineage`, `ltp_lineage` and
  `tree`, and creates three tables.
  - **`taxonomy_primary`** (`id, domain, phylum, class, "order", family, genus, species,
    strain, lineage`):
    - LTP records with `ltp_assignment.lin` (NULL if unassigned), UNION ALL GTDB records
      with `gtdb_lineage.lin`, restricted to tree tips;
    - rank columns from `bare_names(lin)`; `strain` is `NULL::VARCHAR`; `lineage` is
      `format_gg2(lin)`;
    - an unassigned LTP tip's lineage is `d__; p__; c__; o__; f__; g__; s__`, as pltax
      wrote it. None are tips in the reference;
    - a GTDB id with two rows gives two rows, as in pltax (D12, M8).
  - **`taxonomy_secondary`**, the same columns, is pltax's fill (A.6):
    1. LTP records whose final lin is NULL or has a NULL rank;
    2. each NULL rank filled with the base name from `ltp_lineage.lin`. The `*_poly`
       fields of `ltp_assignment.lin` are kept, so a filled rank gets no suffix;
    3. kept only if all seven ranks are set;
    4. restricted to tree tips.
  - **`provenance(id, source, method, rank, n_alternatives, matched_gtdb_id)`:** one row
    per distinct id in `taxonomy_primary`. LTP rows (`source = 'ltp'`) come from
    `ltp_assignment`; GTDB rows have `source = 'gtdb'` and NULLs.
- **`write_tsv(con, table, path)`:**
  - `COPY (SELECT id, lineage FROM table ORDER BY lineage, id) TO path` as tab-separated
    csv with no header;
  - raises `ValueError` first, naming the ids, if an id or lineage holds a tab, a
    newline or `"`, since tax2tree can't read quoted fields.
- **`write_outputs(con, prefix)`** writes `<prefix>.primary.tsv` and
  `<prefix>.secondary.tsv`, and logs their line counts.

##### `miintax/pipeline.py` (planned as `build.py`)

`build(con, *, tree, gtdb_metadata=(), gtdb_qc_failed=None, gtdb_release=None, ltp=None,
ltp_release=None, taxdump=None, cache_dir=None)`:
- raises `ValueError` unless exactly one of `gtdb_metadata` and `gtdb_release` is
  given, `gtdb_qc_failed` comes only with `gtdb_metadata`, and exactly one of `ltp` and
  `ltp_release` is given;
- runs `load_gtdb` or `load_gtdb_release`, `load_ltp` or `load_ltp_release`,
  `load_ncbi`, `load_tree`, `exact_pass`, `phylo_pass` and `build_outputs`, in that
  order, and logs the total time.

`miintax/__init__.py` exports `connect` and `build`.

##### `miintax/cli.py`

`main(argv=None)` returns an exit code. argparse, with the subcommand `build` and the
options in §4.7.
- **Argument errors** go through `parser.error` (exit 2): both or neither GTDB source;
  `--gtdb-qc-failed` without `--gtdb-metadata`; both or neither LTP source; an existing
  database file ("remove it or pass --database"); an output directory that doesn't
  exist.
- **A failure during the build** (`ValueError`, `MiintUnavailable`, `FileNotFoundError`,
  `duckdb.Error`) prints `miintax: error: …` and exits 1.
- Logging at INFO to stderr.
- `pyproject.toml`: `[project.scripts] miintax = "miintax.cli:main"`.

##### Tests

**Infrastructure,** with no expected values changed:
- `PLTAX_TREE` and the pass runner move from `test_phylo.py` to `tests/pass_inputs.py`;
- `pltax_final()` moves from `test_parity_phylo.py` to `tests/reference.py`;
- `write_tsv`, `write_ltp` and `write_dmp` move from `test_sources.py` and
  `test_releases.py` to a new `tests/input_files.py`.

**`tests/test_output.py`** runs pltax's test records through the passes on `PLTAX_TREE`
(`gd=0.01`). Final state: LA and LB species, exact; LC species, phylogenetic,
`gC sC_B`; LD genus, exact; LE order, exact.
- **Primary:** LTP and GTDB lines, tree tips only; a tree without LE and GE drops both.
- **Secondary fill:** LE, cut at order, gets `f__fX; g__gX; s__gX sX` from LTP with no
  suffixes; LD gets `s__gC sD`; complete records are absent; a record whose LTP lineage
  can't complete the fill is dropped.
- **Taxonomy tables:** the exact columns; GB's row is `gB_A` / `gB_A sB`, `strain`
  NULL, `lineage` equal to `format_gg2`.
- **TSV bytes:** the whole primary file, written out in the test: `id\tlineage\n`, no
  header or quotes, ordered by lineage then id, tied lineages (GA, LA) by id. An empty
  table gives an empty file; a lineage holding a tab raises.
- **Provenance:** its columns, and the rows for LC (phylogenetic, GD), LD (exact) and a
  GTDB id.
- **`build()`** on tiny input files creates every table; `write_outputs` writes both
  files.

**`tests/test_cli.py`:** each argument error exits 2 with its message; `build --help`
exits 0; a tiny end-to-end `main([...])` exits 0 and writes both TSVs and a database
holding `taxonomy_primary`; `python -m miintax.cli build --help` runs in a subprocess.

**`tests/test_parity_build.py`** (parity tier): `build()` on the raw reference inputs,
then `write_outputs` into `tmp_path`. One test per file compares byte lines with ref1
under §5.3's definition and pins the numbers there, with |*A*| = 351 and |*P*| = 569.

At red both new modules fail to import; each test is run once against a stand-in from
the scratchpad to show it fails at its own assertion.

##### Green, refactor, review

- **Green:** `output.py`, `pipeline.py`, `cli.py`, `__init__` and the script; reinstall
  editable; run all tiers; time `miintax build` on the reference inputs. Mutation
  checks: suffixes filled in the secondary, no restriction to tips, sorting by lineage
  only, quoting.
- **Refactor:** tidy; an M6 result section (runtime, memory, parity, deviations); A.6;
  the `miintax build` command in CLAUDE.md.
- **Review:** `/code-review medium` on the milestone diff, then the user's review, then
  the squash into `M6: Outputs, CLI, end-to-end parity` with `m6-phases-backup`.

#### M6 result

- **Modules:**
  - `miintax/output.py`: `build_outputs`, `write_tsv` and `write_outputs`;
  - `miintax/pipeline.py`: `build()`;
  - `miintax/cli.py`: `miintax build`;
  - `miintax` exports `connect` and `build`, and `pyproject.toml` installs the
    `miintax` script.
- **Tests:** 43 new.
  - `test_output.py` (26) runs pltax's records through the passes, plus three extra
    LTP records: one with suffixes in LTP's own lineage, one without a species, and
    one that matches nothing.
  - `test_cli.py` (15) and `test_output.py`'s `build()` tests run a tiny build from
    files that `tests/input_files.py` writes.
  - `test_parity_build.py` (2) builds from the raw reference inputs.
  - All tiers: 247 pass; the unit tier has 230 passed and 17 skipped in 14 s.
- **Parity:** the definition in §5.3 holds, with exactly the prototype's numbers:
  |*A*| = 351, |*P*| = 569, *U* ⊆ *A*; primary 29,625 lines against ref1's 29,625,
  28,789 kept and byte-equal; secondary 4,944 against 4,897, 4,123 kept and
  byte-equal. Provenance has one row per primary line: 12,002 GTDB genomes and 17,623
  LTP records.
- **Runtime and memory** of `miintax build` on the reference inputs (`/usr/bin/time
  -l`; three runs each, byte-identical files):

  | Database | Time | Max RSS | Peak footprint |
  |---|---|---|---|
  | file, `PREFIX.duckdb` (203 MB) | 11.3–11.5 s | 3.30–3.42 GB | 1.14–1.17 GB |
  | `:memory:` | 9.3–9.5 s | 3.98–4.03 GB | 1.65–1.72 GB |

  pltax took 56–76 s and 4.2–4.5 GB. The plan expected under 3 GB, from a prototype
  that measured 2.95 GB. The peak comes from miint's taxdump readers: reading the
  2024-09-13 dump adds about 2 GB of RSS (names about 1.1 GB, nodes 1.3–1.5 GB), from
  the `.tar.gz` or an extracted directory alike, while the resulting `ncbi_names`
  holds 0.3 GB. miintax's own stages add little after that.
- **Mutation checks:** each mutant of `output.py` fails at least one test: suffixes
  filled in the secondary; no restriction to tips in the primary, or in the secondary;
  incomplete records kept in the secondary; sorting by lineage only; no check for
  fields tax2tree can't read.
- **Deviations from the plan:**
  - `build()` lives in `miintax/pipeline.py` (decided with the user in green).
  - One parity test compares both files, so one build covers both; a second checks
    provenance.
  - Tests beyond the plan: suffixes in LTP's own lineage aren't filled; a record that
    matches nothing; a GTDB id with two rows (D12); `build()` through the release
    shortcuts; a failed build keeps its partial database; `--miint-extension`.
  - With permission, the duplicate-id test's two expected rows were put in byte order
    in green; the lineages were unchanged.
- **Open for review:** a failed build keeps its partial database, as planned, so
  rerunning the same command is refused until that file is removed. Decided in review:
  keep it.

#### M6 review

`/code-review medium` on `f2450d7..44f76f5` (2026-11-10): 9 findings, each checked
against the code, DuckDB and the reference build.
- **Fixed, with tests:**
  - **A miint that failed to load left a database file** (12 KB, checked with a
    repository that can't be reached), so the rerun was refused. The CLI now loads
    miint in memory first.
  - **The primary file was written before the secondary table was checked,** so a bad
    secondary row left one new file beside an old one. Both are checked first.
  - **An empty or NULL field got through:** DuckDB's writer quotes `''` as `""` and
    writes NULL as an empty field (checked; it quotes nothing else besides tab, CR, LF
    and `"`). `write_tsv` now refuses both. The passes can't produce either: ids are
    tree tips and lineages always hold the tags.
  - **Only FileNotFoundError among OSErrors was reported;** a PermissionError from the
    LTP cache's `mkdir` was a traceback. The CLI now catches OSError.
  - **An `--output` naming a directory** wrote hidden files (`results/.primary.tsv`). It
    is refused.
- **Decided with the user:**
  - existing `PREFIX.primary.tsv` or `PREFIX.secondary.tsv` are refused, like the
    database, so the files and the database always come from one build;
  - a failed build keeps its partial database, and the message now names it.
- **Dismissed, with evidence:**
  - **an id that is both an LTP record and a GTDB genome** would give two primary lines:
    none in the reference, GenBank accessions can't take the `G` + 9 digits form, and
    pltax concatenated the same way. M8's I2 checks ids per file;
  - **the source checks are written in both the CLI and `build()`:** the CLI's
    messages name options and `build()`'s name parameters, both pinned by tests; three
    one-line checks;
  - **`_taxonomy` formats each rank twice** (in `bare_names` and in `format_gg2`):
    `build_outputs` takes 0.13 s on the reference.
- **After the fixes:** 258 pass on all tiers; the unit tier has 241 passed and 17
  skipped. `miintax build` on the reference inputs takes 11.6 s and 3.21 GB, with files
  byte-identical to before.

### M7: Retire pltax

*Status: done (2026-11-12); reviewed and approved. Plan: not required.*

- **Scope:**
  - Delete `pltax/`, which needs your permission.
  - Move `data/*.ndjson` to `miintax/data/`; they stay unused until M13.
  - Update the docs.
- **Exit:** every tier is green, and nothing in the repository uses polars, skbio or bp.
  Then merge `miintax` into `main` (Q15).
- **Decided (2026-11-12):**
  - delete `pltax/`, its bytecode caches and `pltax.egg-info/`, and the stray
    `local-cache/` (D15's 62 MB of NCBI caches);
  - no red phase, since nothing changes behavior;
  - after the squash, `main` is fast-forwarded to `miintax`; the user decides on
    pushing;
  - the phase-backup branches of M1–M6 are deleted.

#### M7 result

- **Removed:** `pltax/`, its code and its own tests (19 files), and the untracked files
  above. Nothing in the repository imports polars, skbio, bp or pltax.
- **Moved:** `data/*.ndjson` to `miintax/data/` (58 GTDB and 108 LTP corrections). They
  aren't packaged until M13 reads them.
- **pyproject.toml:** the pltax exclusions are gone.
- **Docs:** CLAUDE.md (how to run pltax again from `8340342`; the corrections data;
  merging each milestone into `main`), README.md, §3, §4.1 (the seven miint functions,
  stale since M5a), §4.3 and R4.
- **Tests:** 258 pass on all tiers; the unit tier has 241 passed and 17 skipped in
  14 s.

#### M7 review

`/code-review medium` on `60f7e2b..93923a3` (2026-11-12): 8 findings, all in the docs.
- **Fixed:** D7 now names `miintax/data/`; `test_lineage.py` cites pltax's test file at
  `8340342`; CLAUDE.md names the corrections as the exception to "no data files";
  M13 notes that the corrections must be declared as package data; §2.1 says `main` is
  fast-forwarded and `miintax` stays the working branch.
- **Decided with the user:** Q9's struct is kept until M14, which now owns the
  decision.
- **Dismissed:** the test commands with `--rootdir pltax -c pltax/pyproject.toml
  pltax/tests` name the repository's own directory, which is called `pltax`, and work
  as written; M1's "`pltax/` stays until M7" records M1's scope. The untracked files in
  the repository root are the user's, kept on purpose.

### M8: Invariants and diff tooling

*Status: done (2026-11-12); reviewed and approved. Plan: required. The approved plan is below,
followed by the result and the review.*

- **Goal:** measure output quality before M9–M13 change behavior.
- **`miintax check`** reports these invariants over primary ∪ secondary:
  - **I1:** each label (rank and full label) has exactly one parent label;
  - **I2:** each id appears once per file (D12);
  - **I3:** every id is a tree tip;
  - **I4:** no gaps between assigned ranks;
  - **I5:** two builds are identical.
- **`miintax diff OLD NEW`** reports changes rank by rank, joined with provenance.
- **Red tests:** a fixture that violates each invariant, and diff fixtures.
- **Exit:** the invariant report for the M6 build is recorded here. It is the baseline for
  M9–M13.
- **Decided (2026-11-12):**
  - **Q10, fail on any violation.** A build whose outputs violate any invariant writes
    no TSV and exits 1. The database keeps the violations in `invariant_violations`,
    and the message names them. `miintax build --allow-violations` (in Python,
    `write_outputs(…, allow_violations=True)`) writes the files anyway, still logging
    every violation. It is for measurement, never for a release. The reference build
    violates I1 until M11 fixes D9, so until then its baselines and diffs use the flag.
  - **D12:** a GTDB id with several rows fails the build, naming the ids, both in
    `load_gtdb` and in the exact pass's input checks. The polyphyletic pass's handling
    of multi-row genomes becomes unreachable. With the user's permission, its test and
    the D12-tagged output test are removed, and the D12 sources test changes to expect
    the error.
  - **`miintax check PREFIX --tree NEWICK`** reads the two TSVs and the tree, so pltax's
    ref1 can be checked too. `build` runs the same checks on its own tables.
  - **Baselines** for M9–M13's diffs are rebuilt from git (§5.4). Nothing is stored.

#### M8 plan

##### Measured before the plan

Read-only, on M6's reference build (from M6's review) and on ref1, each with the
reference tree:

| | I1: labels with more than one parent | I2 | I3 | I4 |
|---|---|---|---|---|
| miintax (M6 build) | 41: genus 40, family 1. All involve the secondary file; 21 within the secondary alone, none within the primary | 0 | 0 | 0 |
| pltax ref1 | 18: genus 17, order 1. 9 within the secondary, 1 within the primary | 0 | 0 | 0 |

16 of the labels violate I1 in both. These are D9: the secondary fill puts an LTP label
under a GTDB parent. For example, `f__Bacillaceae` is under `o__Bacillales` in 69
primary and 10 secondary lines, and under `o__Caryophanales` in 41 secondary lines.
M5b's conflicts cut more records above genus, and the fill completes them, so miintax
has more of these than pltax.

##### Lines and labels

Both commands work on **lines**: `lines(file, id, lineage)`, where `file` is
`'primary'` or `'secondary'`.
- `build` makes them from `taxonomy_primary` and `taxonomy_secondary`.
- `check` and `diff` read them from the TSVs with DuckDB's `read_csv`: tab-separated, no
  header, `quote = ''`, `escape = ''`, `columns = {'id': 'VARCHAR', 'lineage':
  'VARCHAR'}`, `auto_detect = false`. A line with a third field fails the read.

A lineage is split on `'; '`. Part *i* is the label at rank *i*, tag included; a bare
tag (`f__`) means the rank is empty. A lineage that isn't seven parts carrying
`constants.TAGS` in rank order is **malformed**. `check` and `diff` raise `ValueError`
for malformed lines, naming up to 5 ids. That is an input error, not an invariant.

##### `miintax/invariants.py`

`check_invariants(con)` reads `lines` and `tree`, and creates
`invariant_violations(invariant, file, id, label, detail)`, all VARCHAR.

| Invariant | Rule | Violation rows |
|---|---|---|
| **I1** | Over primary ∪ secondary, each non-empty label at ranks 2–7 has exactly one parent: the part at rank *i*−1, which may be a bare tag | One per label. `file` and `id` are NULL. `detail` lists the parents with their line counts per file, e.g. `o__Bacillales (primary 69, secondary 10); o__Caryophanales (secondary 41)` |
| **I2** | Each id appears once per file | One per (file, id); `detail` is the line count |
| **I3** | Every id is a tree tip (`tree WHERE is_tip`) | One per (file, id) |
| **I4** | No gap: no empty part is followed by a non-empty one | One per (file, id); `label` is the first empty tag, `detail` the lineage |

`summary(con)` returns rows (invariant, description, n, by_rank) for the report, where
`by_rank` is I1's count per rank.

I5, two builds being identical, isn't a check on one output: `miintax diff` reports no
change between two builds, and a parity test pins it.

##### `write_outputs` and `build()`

- **`write_outputs(con, prefix, allow_violations=False)`:** after the writability
  checks, if `invariant_violations` has rows and `allow_violations` is false, it raises
  `InvariantViolations` (a `ValueError`) before writing anything. The message reads,
  for example, "41 invariant violations (I1: 41 labels): see invariant_violations in
  the database; --allow-violations writes the files anyway". With `allow_violations`,
  it logs a warning per invariant and writes the files.
- **`pipeline.build()`** runs `check_invariants` after `build_outputs`, over the `lines`
  view of the taxonomy tables.

##### `miintax/diff.py`

`diff_outputs(con)` reads `old_lines` and `new_lines`, and `old_provenance` and
`new_provenance`, each possibly empty. It creates `output_diff(file, id, change, rank,
old_lineage, new_lineage, old_method, old_rank, new_method, new_rank,
new_n_alternatives, new_matched_gtdb_id)`:
- `change` is `added`, `removed` or `changed`;
- `rank` is the most general rank whose label differs;
- identical lines are left out.

`summary` gives, per file:
- the old and new line counts;
- added, removed, changed;
- changed lines by rank, domain to species;
- changed LTP lines by (old method → new method).

Provenance comes from a database: `--old-database` and `--new-database`, by default
`PREFIX.duckdb` when it exists. The report says when a side has none, as ref1 doesn't.

##### `miintax/cli.py`

- **`build`** adds `--allow-violations`. Violations without it exit 1 with the message,
  and the database is kept, as for other failures.
- **`check PREFIX --tree NEWICK [--details PATH] [--miint-extension PATH]`** connects in
  memory, reads the lines, loads the tree (`tree.load_tree`), runs `check_invariants`
  and prints the report to stdout. `--details` writes every violation row as a TSV with
  a header. It exits 0 if all hold, 1 if any is violated, and 2 on a usage error or an
  unreadable or malformed input ("trouble" is 2, as in diff(1)).
- **`diff OLD NEW [--old-database PATH] [--new-database PATH] [--details PATH]
  [--miint-extension PATH]`** prints the report; `--details` writes `output_diff` as a
  TSV. It exits 0 when the outputs are identical, 1 when they differ, and 2 on trouble.

The report is plain text, for example:

```
I1 each label has one parent: violated by 41 labels (family 1, genus 40)
  f__Bacillaceae: o__Bacillales (primary 69, secondary 10); o__Caryophanales (secondary 41)
  … (5 examples)
I2 each id appears once per file: holds
I3 every id is a tree tip: holds
I4 no gaps between ranks: holds
```

##### D12 (`sources.py`, `exact.py`)

- **`load_gtdb`** raises `ValueError("gtdb_lineage: duplicate ids: …")` instead of
  warning. Rows without an id are still kept and logged; they can't be tree tips.
- **`exact._check_inputs`** also refuses duplicate `gtdb_lineage` ids, as it already
  does for LTP, since the passes can run on tables built elsewhere.
- **The polyphyletic pass** keeps its SQL, which is correct for one row per genome. In
  refactor, its docstrings drop the multi-row wording.

##### Tests

**`tests/test_invariants.py`,** on hand-written `lines` tables and a small tree:
- one fixture per invariant that violates it and only it, checking the exact violation
  rows;
- a clean fixture with no rows;
- I1 across files (a label under one parent in primary and another in secondary);
- I1 with a bare-tag parent;
- species labels;
- malformed lineages raise.

**Build-level tests** (`tests/test_output.py`, `tests/test_invariants.py`):
- the tiny build has no violations and writes its files;
- a new conflicting tiny build, `write_conflict_inputs` in `tests/input_files.py`,
  violates I1. `write_outputs` raises `InvariantViolations` and writes nothing; with
  `allow_violations=True` it writes, and `invariant_violations` holds the I1 row.

The conflicting build:
- GTDB: G1 `…;o__O1;f__F1;g__G1;s__G1 a`, G2 `…;o__O1;f__F1_A;g__G2;s__G2 b`, G3
  `…;o__O2;f__F3;g__G3;s__G3 c`.
- LTP AB9: lineage `…;O2;F1;Gq`, species `Gq r`. F1 is split, so AB9 matches at order
  O2. Its nearest genome, G3, carries F3, so the tree doesn't place it. The secondary
  fill gives `o__O2; f__F1`, while G1's primary line has `o__O1; f__F1`.
- Green confirms this derivation before anything else.

**`tests/test_diff.py`:**
- hand-written old and new TSVs: added, removed, changed at genus and at species,
  unchanged left out;
- provenance joined from a small database, and absent on one side;
- identical outputs give no rows;
- the summary counts.

**`tests/test_cli.py`:**
- `check`: exit 0 on the tiny build's files; exit 1 on a fixture with a violation, with
  the report lines and the `--details` TSV; exit 2 on a missing file and on a malformed
  line;
- `diff`: exit 0 and 1, the report, `--details`;
- `build` on the conflicting inputs: exit 1, no TSVs, the database holds
  `invariant_violations`, and stderr names I1 and `--allow-violations`. With the flag,
  exit 0 and the files are written;
- `--help` lists the new subcommands.

**D12:**
- `test_sources`: the D12-tagged test changes to expect `ValueError` naming
  G000000002. Rows without an id are still kept and logged.
- `test_exact`: new, a duplicate GTDB id is refused.
- **Removed, with the user's permission:**
  `test_phylo::test_a_genome_with_two_gtdb_rows_counts_both` (unreachable) and
  `test_output::test_a_gtdb_id_with_two_rows_gives_two_primary_lines`.

**Parity tier** (`tests/test_parity_invariants.py`):
- the baseline report on the reference build, built with `build()` and checked through
  the same path as `check`: I1 41 (family 1, genus 40), I2–I4 0;
- the same check on ref1 with the reference tree: I1 18 (order 1, genus 17), I2–I4 0;
- **I5:** two builds from the reference inputs, written with `allow_violations=True`,
  are byte-identical, and `diff_outputs` has no rows. This adds about 20 s to the
  parity tier.
- `test_parity_build`'s fixture passes `allow_violations=True`; no expected values
  change.

At red, the new modules fail to import; each test is run once against a stand-in from
the scratchpad to show it fails at its own assertion.

##### Green, refactor, review

- **Green:**
  - implement the pieces above, run all tiers and time the parity tier;
  - `miintax build` on the reference inputs: without the flag, exit 1, no TSVs and the
    I1 message; with it, files byte-identical to M6's;
  - `miintax check` on the build and on ref1, confirming the counts above;
  - `miintax diff` between two builds (exit 0) and between ref1 and the build (the
    summary);
  - mutation checks: I1 ignoring the secondary file; I2 counting across files; I4
    allowing gaps; `write_outputs` ignoring violations; diff's rank off by one.
- **Refactor:**
  - tidy, and drop the multi-row wording from the polyphyletic pass's docstrings;
  - an M8 result section: the baseline report for the build and for ref1, both `check`
    outputs, and the diff of ref1 against the build; the D12 row, §4 and A.6 where
    affected;
  - CLAUDE.md: the `check` and `diff` commands, and the reference build example with
    `--allow-violations` and why;
  - README.md: `check` and `diff`, and what a failed invariant does.
- **Review:** `/code-review medium` on the milestone diff, then the user's review, then
  the squash into `M8: Invariants and diff tooling` with `m8-phases-backup`, keeping
  this plan's commit separate. `main` is then fast-forwarded.

#### M8 result

- **Built as planned, with these decisions made in red and green:**
  - `build_outputs` creates the view `lines` and runs `check_invariants`, so any caller
    that builds the outputs has them checked; `build()` gets both through it.
  - `output_diff` has a `source` column (`gtdb` or `ltp`, from the new side's
    provenance, else the old's), so the report can count changed LTP lines by method.
  - `diff` refuses an id that is twice in one file, since its lines can't be paired.
  - A line is malformed without an id, or if its lineage isn't seven ranks separated by
    `'; '`, each starting with its tag and holding no `;`.
  - Names: `output.read_outputs(con, prefix, table)`; `diff.read_side(con, side, prefix,
    database=None)`, which returns the database it read or None;
    `invariants.summary`, whose rows are `(invariant, description, n, breakdown)`, the
    breakdown by rank for I1 and by file for I2–I4; `invariants.enforce_invariants`;
    `sql.duplicates`.
  - A build logs `invariants: all hold`, or the tally (`41 invariant violations (I1:
    41 labels)`). With `--allow-violations`, it also warns once per violated invariant.
- **The baseline,** from `miintax check` with the reference tree (2026-11-12). The
  build was made with `--allow-violations`, and its files are byte-identical to M6's.
  Both exit 1.

  The build:
  ```
  I1 each label has one parent: violated by 41 labels (family 1, genus 40)
    f__Bacillaceae: o__Bacillales (primary 69, secondary 10); o__Caryophanales (secondary 41)
    g__Acidovorax: f__Burkholderiaceae_C (primary 13, secondary 2); f__Comamonadaceae (secondary 2)
    g__Aliiroseovarius: f__Rhodobacteraceae (primary 7); f__Roseobacteraceae (secondary 1)
    g__Ammoniphilus: f__Paenibacillaceae (secondary 1); f__RAOX-1 (primary 1)
    g__Anaerotignum: f__Anaerotignaceae (primary 2); f__Lachnospiraceae (secondary 3)
    and 36 more
  I2 each id appears once per file: holds
  I3 every id is a tree tip: holds
  I4 no gaps between ranks: holds
  ```
  pltax's ref1:
  ```
  I1 each label has one parent: violated by 18 labels (order 1, genus 17)
    o__Symbiobacteriales: c__Sulfobacillia (primary 3); c__Symbiobacteriia (primary 2, secondary 2)
    g__Ammoniphilus: f__Paenibacillaceae (secondary 1); f__RAOX-1 (primary 1)
    g__Aquibacillus: f__Amphibacillaceae (primary 1); f__Bacillaceae_C (secondary 1)
    g__Bacillus: f__Bacillaceae (primary 50, secondary 5); f__Bacillaceae_C (secondary 4); f__Bacillaceae_D (secondary 2); f__Bacillaceae_H (secondary 1); f__Bacillaceae_I (secondary 2)
    g__Comamonas: f__Burkholderiaceae_C (primary 24, secondary 2); f__Comamonadaceae (secondary 1)
    and 13 more
  I2 each id appears once per file: holds
  I3 every id is a tree tip: holds
  I4 no gaps between ranks: holds
  ```
  - **The build:** all 41 I1 labels involve the secondary file. 21 have two parents
    among the secondary file's lines alone, and none among the primary's.
  - **ref1:** 9 and 1.
  - `test_parity_invariants` pins both.
- **ref1 against the build** (`miintax diff`, exit 1; ref1 has no database, so no
  provenance):
  ```
  primary: 29,625 lines -> 29,625 lines; 0 added, 0 removed, 589 changed
    changed by rank: phylum 2, class 3, order 55, family 127, genus 355, species 47
    changed LTP lines by method: none -> exact 443, none -> phylogenetic 105, none -> ncbi_synonym 41
  secondary: 4,897 lines -> 4,944 lines; 48 added, 1 removed, 334 changed
    changed by rank: phylum 1, class 2, order 56, family 126, genus 149
    changed LTP lines by method: none -> exact 252, none -> phylogenetic 71, none -> ncbi_synonym 11
  ```
  Every line that differs is for an id in *U* ∪ *A* ∪ *P*, since parity (§5.3) holds
  outside them. The secondary file's 48 added lines and 1 removed line are its net 47
  extra lines.
- **I5:** two builds from the reference inputs give byte-identical files, and
  `miintax diff` between them exits 0, as does `test_parity_invariants`.
- **Cost:**
  - `miintax build` takes 11.3 s and 2.8–3.0 GB, as in M6;
  - `check` takes 0.4 s and 0.5 GB on the reference tree;
  - `diff` takes 0.2 s.
- **D12:** `load_gtdb` and the exact pass refuse a GTDB id with several rows, naming
  it. Rows without an id are still kept and logged. The polyphyletic pass keeps its SQL;
  its docstrings no longer mention genomes with several rows.
- **Tests:** 310 pass on all tiers, in 110 s. The unit tier has 290 passed and 20
  skipped, in 17.6 s.
  - The unit-tier budget is raised to 20 s (§5.1; the user, 2026-11-12). Parallel
    tests would need pytest-xdist, and would run several 3 GB parity builds at once.
  - The parity tier gains three reference builds, about 28 s.
  - **Removed, with permission:** `test_phylo`'s and `test_output`'s tests of a GTDB id
    with two rows.
- **Red:** against a scratchpad stand-in, 53 new or changed tests failed at their own
  assertions. Two passed:
  - the CLI test of `--allow-violations`, because the stand-in dropped the flag; a
    mutant below kills it;
  - the test that rows without an id are kept, which is existing behavior.
- **Fixed in green:** `test_parity_invariants`' helper for the "within one file" counts
  had counted labels whose parents all come from one file. It now counts labels with
  two parents among one file's lines, which is what 21/0 and 9/1 measure. No expected
  value changed.
- **Mutation checks,** with the number of tests each fails; all were killed:

  | Mutant | Tests failed |
  |---|---|
  | I1 reading the primary file only | 10 |
  | I2 counting across files | 26 |
  | I3 counting any node, not just tips | 1 |
  | I4 allowing gaps | 2 |
  | `write_outputs` ignoring violations | 3 |
  | the diff's rank off by one | 5 |
  | `build` ignoring `--allow-violations` | 3 |

#### M8 review

`/code-review medium` on `0642d68..7cfdc05` (2026-11-12): 7 findings, each checked
against the code.

**Fixed,** with review red and green commits:
- **I4:** it gave two rows for an id twice in a file with two gapped lineages. It now
  gives one row per (file, id), with the lineage that sorts first.
- **Failure message:** a build that fails on invariants said its database "keeps the
  stages built before the failure". It now says the database keeps every stage, and
  the violations in `invariant_violations`.
- **Stale databases:** `diff` took provenance from `PREFIX.duckdb` without checking that
  it belonged to those files, so a database left by another build would explain the
  lines with that build's methods, silently. It now refuses a database whose taxonomy
  tables don't hold exactly the files' lines.
  - The first version of this check had a precedence bug:
    `lines EXCEPT ALL primary UNION ALL secondary`.
  - The CLI tests caught it. The unit test now also covers a database with secondary
    lines, and fails if the parentheses are removed.
- **`--details`:** `check` and `diff` overwrote an existing file, which could be one of
  an output's own TSVs. An existing file is now a usage error (exit 2), as an existing
  output is for `build`.

**Dismissed:**
- `check` runs the malformed-line check twice, in `read_outputs` and
  `check_invariants`. Both entry points need it, and it takes milliseconds on 34,569
  lines.
- `summary()` is recomputed two or three times per build. It is four queries over a
  table of a few dozen rows.

**Simplified, at the user's request:** the plan had kept the polyphyletic pass's SQL
for genomes with several GTDB rows, which is dead now that D12 is fixed.
- `phylo_candidates` no longer groups by genome to combine rows (`max`/`bool_or`).
- `phylo_assignment` takes the matched genome's one lineage (`any_value`), not the
  first by GG2 string.
- Provenance's GTDB rows drop their `DISTINCT`.

No output changed: every tier passes, parity included.

**Tests:** 314 pass on all tiers, in 111 s. The unit tier has 294 passed and 20
skipped, in 18.5 s.

### M9–M13: Fixes

*Each: Plan required. Each lists the expected test values it may change. Exit: the
invariant report and a `diff` against the previous milestone, with every changed record
explained.*

- **M9 Type strains first** (D3, D16; Q11, decided 2026-11-13): a record whose type
  strain has a GTDB genome takes GTDB's lineage for it, and the other records keep
  name matching and the tree. D3 and D16 for those other records move to M11, and D1
  to M10. **Done (2026-11-13);** see below.
- **M10 qc_failed policy** (D1's source, D11; Q12, decided 2026-11-13): `qc_failed` is
  dropped, and a GTDB record with only a domain is neither written nor used as a
  nearest genome. **Done (2026-11-13);** see below.
- **M11 Consensus parent and a consistent secondary file** (D2, D9; decided
  2026-11-13): a record of a genus GTDB splits, which its names and the tree leave
  above genus, takes GTDB's consensus parent; the secondary file takes GTDB's lineage
  above the most specific LTP label GTDB uses, and keeps LTP's names below it; a genus
  GTDB has only in suffixed pieces takes the one piece the record's lineage allows (an
  addendum, 2026-11-17). D3 and D16 for the records without a type genome, which M9
  moved here, are recorded for the later correctness work. **Done (2026-11-17);** see
  below.
- **M12 Nearest-tip semantics** (D4, D5): **folded into M5b** (2026-11-10, Q18). The
  evidence is in §3.5.
- **M13 Corrections and normalization** (D6, D7, D8, D14):
  - **every correction is checked before any is applied.** The user asked for this on
    2026-11-13, after spot checks raised concerns about some of them.
    - Each record in `miintax/data/*.ndjson` is checked systematically, not sampled:
      58 GTDB records and 108 LTP records.
    - Each record needs its evidence or a stated reason for the correction, kept with
      the record. Today none has either: the files hold only the accession, the
      original and corrected names, and an NCBI taxid.
    - 56 of the GTDB records and 49 of the LTP records have the same original and
      corrected name, and add only the taxid. What each of these is for is part of
      the check.
    - M13's plan decides what happens to a record whose correction doesn't hold up, or
      that has no evidence.
  - corrections become data that states the original value it expects, so a stale
    correction fails loudly;
  - apply the typo corrections;
  - normalize non-breaking spaces;
  - treat `superkingdom` and `domain` as the same rank;
  - declare `miintax/data/*.ndjson` as package data once code reads them:
    `packages = ["miintax"]` alone leaves them out of a wheel, though an editable
    install finds them.

  **Done (2026-11-18):** 14 spelling fixes, 12 renamings both NCBI and GTDB confirm and
  pltax's 2 lineage fixes are applied, each checked at every build; the GTDB file is
  retired; LTP's whitespace is normalized; `superkingdom` reads as `domain`. See below.

### M9: Type strains first

*Status: done (2026-11-13); reviewed and approved. Plan: required. One milestone in
two parts, as M5b: a measured prototype that ends with the user's choice, then the
implementation. The approved plan is below, followed by Part 1's and Part 2's
results and the review.*

- **Goal:** a record whose type strain has a GTDB genome takes GTDB's lineage for that
  genome. The other records keep name matching and the tree, under an ambiguity policy
  for D1, D3 and D16.
- **Decided (2026-11-13):**
  - **Q11, type strains first,** as §3.4 proposed.
  - **The details come from the prototype,** and the user chooses among its measured
    options before any code. The user's guidance on the evidence:
    - the 16S of a GTDB genome, a tip of the tree, can be a contaminant or a poor
      assembly of the ribosomal region;
    - LTP's 16S, and its link to the type strain, are highly trusted;
    - 16S resolves far less than a genome does, and one genome can carry several
      slightly divergent 16S copies;
    - the goal is the best that is pragmatic within these limits. M9 needn't solve it:
      miintax must first be stable as a software project (§2.4). M9 takes a simple,
      defensible rule, and the harder questions are recorded, not solved.
  - **Parity:** `test_parity_build` stays byte-identical to ref1 outside *U*, *A*, *P*
    and a new set *T* (§5.3): the records whose lineage M9 changes by decision, each in
    a measured category. Its expected values change, with permission, when Part 2's
    details are approved.

#### M9 plan

##### Measured during planning

Read-only and in memory, on the reference inputs, after M8's `build()`.

**The link,** as in §3.4:
- The LTP binomial (`taxon_value(lin, 'species')`) is looked up in `ncbi_names` at rank
  `species`, any name class. 16,258 records link by a scientific name and 842 by a
  synonym. 11 binomials give two taxids.
- GTDB metadata rows with that `ncbi_species_taxid` and
  `gtdb_type_designation_ncbi_taxa = 'type strain of species'` are the record's type
  genomes.
- The designations in r232's metadata:

  | Designation | Genomes |
  |---|---|
  | not type material | 871,339 |
  | type strain of species | 29,083 |
  | type strain of heterotypic synonym | 539 |
  | type strain of subspecies | 361 |
  | not used as type | 19 |

**Coverage:** 17,097 of 20,286 LTP records.

| Type genomes per record | 1 | 2 | 3 | 4 | 5 | 6 or more |
|---|---|---|---|---|---|---|
| Records | 12,355 | 3,292 | 975 | 263 | 99 | 113 |

**The first rank where a record's type genomes disagree:**

| Rank | phylum | class | order | family | genus | species | none |
|---|---|---|---|---|---|---|---|
| Records | 11 | 2 | 8 | 12 | 26 | 120 | 16,918 |

The disagreements at phylum come from single outlier genomes. One of *Clostridium
perfringens*' type genomes is in Bacteroidota in GTDB, and one of *Streptomyces
cinereus*' is in Pseudomonadota.

**Against M8's final lineage** (`ltp_assignment`), keeping only the ranks all of a
record's type genomes share:

| Outcome | Records |
|---|---|
| the same lineage | 14,051 |
| the type strain is more specific | 2,156 |
| M8 is more specific | 123 |
| in conflict | 767 |

- **The conflicts by rank:** phylum 14, class 9, order 47, family 56, genus 542,
  species 99.
- **The conflicts by M8's method and rank:**
  - genus, synonym 287;
  - genus, exact 241;
  - species, phylogenetic 98;
  - family, exact 86;
  - genus, phylogenetic 40;
  - other 15.
- 281 of the conflicts have `n_alternatives > 1`.

**The tree against the type strain,** for the 14,615 covered LTP records that are tips:
- the nearest GTDB genome is one of the record's own type genomes for 3,682;
- it agrees with the type strain at family for 14,335 of 14,445 (99%), at genus for
  12,981 of 14,420 (90%), and at species for 4,659 of 14,310 (33%). The low agreement
  at species fits the user's point that 16S resolves far less than a genome does.

**Without a type genome:** 3,189 records, 3,008 of them tips.
- By M8's method and rank: genus exact 1,347; genus phylogenetic 537; family exact 507;
  species exact 483; others 315.
- 50 have `n_alternatives > 1`.

##### Step 0: this plan

This section, Q11 decided, *T* planned in §5.3, and the priority in §2.4. One commit,
`M9 plan: type strains first`, then stop.

##### Part 1: prototype and decision (documentation only)

The prototype runs in memory on the reference inputs, as the planning queries did:
`build()`, then SQL over `read_gtdb_metadata(source := '../gtdb-r232')`, `ncbi_names`,
`gtdb_lineage`, `ltp_assignment`, `nearest_genome` and `tree`. Its code stays out of the
repository. A bounded set of variants:

1. **Designations:**
   - type strain of species only;
   - also of subspecies;
   - also of heterotypic synonyms.

   For each, the coverage gained and its agreement with the tree.
2. **Combining a record's type genomes:**
   - unanimous: the ranks all of them share;
   - majority: the label more than half of them hold, rank by rank from the domain
     down, stopping at the first rank without a majority.

   Measured: robustness to outliers, agreement with the tree (family and genus) and with
   LTP's own lineage from phylum to family, and the records where the two rules differ.
3. **Guards on the link:**
   - binomials with two taxids;
   - a type lineage whose domain differs from LTP's.

   Measured: how many records each guard drops.
4. **The tree as a check, not a veto,** following the user's guidance:
   - conflicts between the type strain and the tree, per rank;
   - a proposal to record a conflict in provenance, for later work;
   - as an option, a veto at phylum, class or order only.
5. **The records without a type genome,** under an ambiguity policy. Each choice is
   scored on the covered records, as a proxy, by its agreement with their type strains:
   - D1, ties in the exact pass: keep the ranks all candidates share, or keep today's
     deterministic choice;
   - D3, genus synonyms: keep them, or drop them, so the record falls to the next rank or
     to the tree;
   - D16, the genus fallback: keep it, or keep it only where the tree agrees at genus.
6. **What each candidate policy changes:**
   - the categories of changed records against M8's lines, which define *T*;
   - the invariant report, I1 included.

The results go into a new §3.6, *Type strains as evidence*. The user then chooses, from
the measured options with a recommendation, simplest first. The decisions and Part 2's
details are recorded here:
- the tables and their columns;
- the provenance values;
- *T*'s categories;
- every expected test value that changes.

One commit, `M9 prototype: type strains as evidence`, then stop, so that Part 2's
details can be approved.

##### Part 2: implementation (a sketch; Part 1 fixes the details)

- **`miintax/sources.py`:**
  - `_gtdb_input` also keeps `ncbi_species_taxid` and `gtdb_type_designation_ncbi_taxa`
    from the metadata. A missing column is an error naming the file, as `accession` is.
    qc_failed rows get NULL, since its file has neither column.
  - The release path shares `_load_gtdb`.
  - `gtdb_raw` and `gtdb_lineage` gain both columns.
- **`miintax/typestrain.py` (new):** `type_strain_pass(con)` reads `ltp_lineage`,
  `ncbi_names` and `gtdb_lineage`, and creates:
  - `type_strain_genomes(id, gtdb_id, taxid, designation)`;
  - `type_strain_assignment(id, rank, lin, n_genomes, …)`, combined by the chosen rule.
- **Precedence:** `ltp_assignment` takes the type strain first, then a placement, then
  the exact or synonym match, under the chosen ambiguity policy (in the exact pass where
  it applies). `method` gains `'type_strain'`, and `provenance` shows it.
- **`pipeline.build()`:** load, then the exact pass, the type-strain pass, the
  polyphyletic pass and the outputs.
- **Tests:**
  - **unit:** the link, by scientific name and by synonym; the designation filter; the
    combination rule with an outlier genome; qc_failed rows never acting as type
    genomes; precedence; the ambiguity policy;
  - **parity:** `test_parity_build` gains *T*. The values that change in
    `test_parity_exact`, `test_parity_phylo` and the invariant baseline are those
    approved in Part 1.
- **Exit** (§5.4): the invariant report, and `miintax diff` against M8 with every
  changed record in a category. M8 is built from `646d5f8` in a worktree outside the
  repository, with `--allow-violations`. Removing the worktree afterwards needs the
  user's permission.

##### Out of scope, recorded for the later correctness work

- Resolving conflicts between a genome and the tree, beyond the chosen check.
- Contaminated or poorly assembled 16S at GTDB tips, and divergent 16S copies.
- qc_failed (M10) and the consensus parent (M11).
- Added by Part 1: the items recorded under its decisions, below.

##### Review and merge

`/code-review medium` on the milestone diff, each finding verified, with review red and
green commits; then the user's review; then the squash into `M9: Type strains first`
with `m9-phases-backup`, keeping this plan's commit separate. `main` is then
fast-forwarded.

#### M9 Part 1 result

The prototype's measurements are in §3.6. The user decided on 2026-11-13, choosing
among them.

##### Decisions

1. **The link.**
   - The LTP binomial is looked up in `ncbi_names` at rank `species`. A binomial that
     is a scientific name links only through scientific names; any other links through
     every name class.
   - Its type genomes are the GTDB genomes with that `ncbi_species_taxid`, designated
     'type strain of species'. The designations for subspecies and heterotypic
     synonyms aren't used.
   - qc_failed rows, which have no designation, are never type genomes.
   - There is no domain guard: it would drop nothing.
2. **Combining:** unanimous, keeping the ranks all of a record's type genomes share.
3. **Precedence:** the type strain's lineage, with two exceptions.
   - Where the name-and-tree lineage agrees with every rank the type strain has and goes
     deeper, the name-and-tree lineage stays (120 records).
   - **Rule 2:** at order or above, where the record's nearest genome conflicts with
     the type strain's lineage and the name-and-tree lineage agrees with the nearest
     genome there, the type genomes aren't used (15 records, at phylum, class or
     order). The domain is included, as the prototype measured it; the user confirmed
     this at M9 green. The reference inputs have no conflict at domain.
4. **The tree is otherwise a check:** the first rank where the nearest genome conflicts
   is recorded.
5. **The defects:**
   - **D1:** no rule. Its two remaining ties come from qc_failed's stale class (M10).
   - **D3 and D16:** fixed for the records with a type genome. For the others, cutting
     the match doesn't remove the genus, because the secondary file writes LTP's genus
     back (§3.6). So they move to M11, with the secondary fill.
6. **Recorded for the later correctness work,** outside M9:
   - the 16S check, which needs LTP's fasta and GTDB's 16S file as inputs;
   - a trinomial link for non-nominate subspecies, to their own subspecies' type genome;
   - the name and the tree agreeing against the type strain at family (3), genus (53)
     and species (98);
   - mixed assemblies, whose 16S matches the record but whose marker genes don't;
   - the 4 records whose deeper name-and-tree labels no type genome holds.

##### The result on the reference inputs

The prototype's numbers, which Part 2 must reproduce:
- **Outcomes:** the type strain is used for 16,962 records; the name-and-tree lineage
  is deeper for 120; rule 2 excludes 15.
- **`ltp_assignment` by method:** type_strain 16,962, exact 2,552, ncbi_synonym 133,
  phylogenetic 635, none 4.
- **Against M8's files:**
  - primary: 2,476 lines change. By rank: phylum 3, class 10, order 82, family 261,
    genus 932, species 1,188.
  - secondary: 4,944 lines become 2,591. 2,353 are removed and 17 change.
- **I1:** 25 labels (family 1, genus 24), all involving the secondary file. I2–I4 hold.
- **Tree conflicts recorded:** phylum 12, class 5, order 29, family 64, genus 1,329,
  species 8,216.

##### Part 2 details

These replace the sketch above where they differ.

- **`miintax/sources.py`:**
  - `_gtdb_input` also keeps `ncbi_species_taxid`, cast to BIGINT, and
    `gtdb_type_designation_ncbi_taxa`.
    - A metadata input without either column is an error naming the file, as for
      `accession`.
    - qc_failed rows get NULL for both.
    - Every r232 metadata row has a numeric `ncbi_species_taxid`.
  - `gtdb_raw` and `gtdb_lineage` gain both columns.
- **`miintax/phylo.py`:** the pass's final table is renamed `name_assignment`, each LTP
  record's lineage from its names and the tree. Its columns and contents are M8's
  `ltp_assignment`.
- **`miintax/typestrain.py` (new),** `type_strain_pass(con)`. It reads `ltp_lineage`,
  `ncbi_names`, `gtdb_lineage`, `name_assignment` and `nearest_genome`, and creates:
  - `type_strain_genomes(id, gtdb_id, taxid, name_class)`, the link;
  - `type_strain_assignment(id, rank, lin, n_genomes, n_lineages, matched_gtdb_id,
    tree_conflict, outcome)`:
    - `rank` and `lin`: the most specific rank all the type genomes share, and their
      lineage cut below it;
    - `n_genomes`, and `n_lineages`, the distinct full lineages among them;
    - `matched_gtdb_id`: the smallest type genome id;
    - `tree_conflict`: the most general rank where the nearest genome's label differs
      from `lin`'s, NULL if none or if the record isn't in the tree;
    - `outcome`: `used`, `name_deeper` or `contradicted` (rule 2), or `no_shared_rank`
      for genomes sharing no rank, which never happens on the reference inputs;
  - `ltp_assignment(id, lin, method, rank, n_alternatives, matched_gtdb_id)`, every
    record's final lineage:
    - where `outcome` is `used`: method `'type_strain'`, the type strain's rank and
      `lin`, `n_alternatives` = `n_lineages`, and its `matched_gtdb_id`;
    - otherwise: `name_assignment`'s row.
- **`pipeline.build()`:** load, then the exact pass, the polyphyletic pass, the
  type-strain pass and the outputs.
  - This deviates from the plan's order, because the type-strain pass needs the
    name-and-tree lineage and the nearest genomes.
- **Provenance:** its columns don't change; `method` gains `'type_strain'`.
- **Logging:** records linked, by name class; the outcomes; tree conflicts by rank.

**Parity, the set *T*:** the LTP ids whose `ltp_assignment` lineage differs from
`name_assignment`'s. There are 2,908.
- By how the type strain differs:
  - more specific: 2,156;
  - in conflict: phylum 8, class 8, order 39, family 56, genus 542, species 99.
- By the name-and-tree method they replace:
  - exact genus 957;
  - exact family 661;
  - phylogenetic genus 464;
  - synonym genus 302;
  - exact order 238;
  - phylogenetic species 98;
  - others 188.

*A* and *P* are computed on `name_assignment` and don't change: 351 and 569. *U* ⊆ *A*
still holds.

**Expected test values that change:**
- **`test_parity_build`:**
  - the sizes (351, 569) become (351, 569, 2,908), for *A*, *P* and *T*;
  - primary `(29,625, 29,625, 836, 836, 28,789, 0, 0, 0, True)` becomes
    `(29,625, 29,625, 2,791, 2,791, 26,834, 0, 0, 0, True)`;
  - secondary `(4,944, 4,897, 821, 774, 4,123, 0, 0, 0, True)` becomes
    `(2,591, 4,897, 322, 2,628, 2,269, 0, 0, 0, True)`;
  - *A* and *P* read `name_assignment`.
- **`test_parity_invariants`, the build's baseline:**
  - I1 41 (family 1, genus 40) becomes 25 (family 1, genus 24);
  - the labels involving the secondary file go from 41 to 25;
  - within one file, (21, 0) becomes (11, 0);
  - f__Bacillaceae's detail becomes `o__Bacillales (primary 69, secondary 1);
    o__Caryophanales (secondary 24)`.

  ref1's baseline and I5 don't change.
- **`test_sources`:** `gtdb_lineage`'s column list gains the two columns.
- **`test_output`:** `STAGES` gains `name_assignment`, `type_strain_genomes` and
  `type_strain_assignment`.
- **Renamed table only, no value changes:** `test_phylo` and `test_parity_phylo` read
  `name_assignment` instead of `ltp_assignment`.
- **Fixtures:** the GTDB metadata fixtures in `tests/input_files.py`, `test_sources`
  and `test_releases` gain the two columns. They get no type designations unless a
  test needs them, so the tiny builds' outputs don't change.

**New tests:**
- **`tests/test_typestrain.py`:**
  - the link through a scientific name and through a synonym, and the scientific name
    preferred when the binomial is both;
  - only 'type strain of species' genomes count, and qc_failed rows never do;
  - genomes that disagree at genus give their shared family;
  - the type strain is used where it is more specific or conflicts;
  - the name-and-tree lineage is kept where it agrees and is deeper;
  - rule 2 at domain, phylum, class and order, but not at genus;
  - a conflict with the tree alone is recorded, and the type strain is used;
  - a record without a type genome keeps its name-and-tree row.
- **`test_sources`:** the new columns, the error for a missing column, and NULLs for
  qc_failed rows.
- **A parity test:** the outcomes and the counts by method above.

#### M9 Part 2 result

Implemented as the Part 2 details say: red `9b7417d`, green `cf4ef91`, then refactor.

##### The reference build

- **The files are byte-identical to the prototype's,** so every number in Part 1's
  result holds. Two builds give byte-identical files (I5).
- **The link:** 17,097 records, 16,258 through a scientific name and 839 through a
  synonym.
- **Outcomes:** used 16,962, name_deeper 120, contradicted 15.
- **Tree conflicts:** phylum 12, class 5, order 29, family 64, genus 1,329, species
  8,216.
- **`miintax check`** (exit 1):
  ```
  I1 each label has one parent: violated by 25 labels (family 1, genus 24)
    f__Bacillaceae: o__Bacillales (primary 69, secondary 1); o__Caryophanales (secondary 24)
    g__Ammoniphilus: f__Paenibacillaceae (secondary 1); f__RAOX-1 (primary 1)
    g__Anaerotignum: f__Anaerotignaceae (primary 2); f__Lachnospiraceae (secondary 1)
    g__Aquibacillus: f__Amphibacillaceae (primary 1); f__Bacillaceae (secondary 1)
    g__Caloramator: f__Caloramatoraceae (primary 5); f__Clostridiaceae (secondary 2)
    and 20 more
  I2 each id appears once per file: holds
  I3 every id is a tree tip: holds
  I4 no gaps between ranks: holds
  ```
- **`miintax diff` against M8** (exit 1):
  ```
  primary: 29,625 lines -> 29,625 lines; 0 added, 0 removed, 2,476 changed
    changed by rank: phylum 3, class 10, order 82, family 261, genus 932, species 1,188
    changed LTP lines by method: exact -> type_strain 1,576, phylogenetic -> type_strain 602, ncbi_synonym -> type_strain 298
  secondary: 4,944 lines -> 2,591 lines; 0 added, 2,353 removed, 17 changed
    changed by rank: family 4, genus 13
    changed LTP lines by method: ncbi_synonym -> type_strain 8, exact -> type_strain 7, phylogenetic -> type_strain 2
  ```
  Every changed line is a record whose type strain is used.
- **Cost:** `miintax build` takes 11.8 s, with a peak of 2.2 GB. The type-strain pass
  takes about 0.2 s.

##### Deviations from the Part 2 details

- **Rule 2 includes the domain,** as above.
- **The link's scientific-name rule** follows Decision 1's wording: a binomial that is
  the scientific name of any NCBI species links only through scientific names. The
  prototype instead preferred scientific names where one of them reached a type genome.
  On the reference inputs both link the same 17,097 records.
- **`at_rank`** moved from `phylo.py` to `lineage.py`, which both passes use.
- **A test runner:** `test_output`'s fixtures ran the two passes and then built the
  outputs, which now need `ltp_assignment`. Red didn't catch this, because the
  polyphyletic pass still created that table then. `tests/pass_inputs.run_all_passes`
  runs all three passes; `test_output` and `test_typestrain` use it. No assertion
  changed.
- **Tests tightened, with permission:**
  - the missing-column test now expects `<file> has no column '<column>'`. Its first
    pattern also matched DuckDB's own binder error, which lists every input file;
  - rule 2's test gains a domain case.

##### Mutation checks

Each mutant ran against `test_typestrain` and `test_sources`; all were killed.

| Mutant | Tests failed |
|---|---|
| the designation filter removed | 4 |
| scientific names not preferred | 1 |
| scientific names only | 14 |
| the first type genome's whole lineage | 3 |
| the name-and-tree lineage never kept when deeper | 1 |
| rule 2 removed | 4 |
| rule 2 at every rank | 1 |
| rule 2 without the domain | 1 |
| rule 2 without the name agreeing with the tree | 1 |
| the tree conflict at the most specific rank | 6 |
| `n_alternatives` always 1 | 1 |
| the largest type genome matched | 1 |
| type genomes sharing no rank used | 1 |
| no check for a missing type column | 2 |
| the taxid not cast | 1 |

##### Tests

**336 pass on all tiers, in 122 s.** The unit tier has 315 passed and 21 skipped.
- **The unit-tier budget is raised to 25 s** (§5.1; the user, 2026-11-13). The tier
  takes about 21 s; it was 18.5 s at M8. The 17 new tests add about 2 s, and no single
  test is slow.

#### M9 review

`/code-review medium` on `841e8c2..6e869a7` (red, green and refactor; 2026-11-13): 10
findings, each checked against the code and the reference build.

**Fixed:** the module docstring said that a subspecies' type strain doesn't count,
which reads as if subspecies records weren't linked. It now says that a subspecies
record links through its species' binomial, so a non-nominate subspecies takes its
species' type strain: another strain, and another species where GTDB has raised the
subspecies to one. There are 231 such records, all used at species. Part 1 recorded
the trinomial link for later work. No code changed.

**Dismissed, as decided in Part 1:**
- **The name-and-tree lineage kept where it goes deeper,** without checking that a type
  genome holds the deeper labels. Part 1 recorded the 4 records where none does.
- **Rule 2 needs a name label at the conflicting rank.** Without one, the name can't
  agree with the tree, and the tree alone doesn't overrule a type genome. Of the 31
  records whose nearest genome conflicts at order or above and that keep their type
  strain, 30 have a name label that disagrees with the tree, and 1 has none.
- ***A* is read from `name_assignment`,** as the Part 2 details say. A type strain's
  `n_lineages > 1` isn't an arbitrary choice: its lineage is cut to the ranks its type
  genomes share.
- **A missing type column fails** instead of building, as the Part 2 details say. The
  example given, an older release through `--gtdb-release`, can't be built at M8
  either: GTDB doesn't serve releases 89, 95, 202 or 207 at the paths miint reads
  (404).

**Dismissed, measured:**
- **A binomial that links to several NCBI species** pools their type genomes, which are
  then cut to the ranks they share. Only 2 records link through more than one taxid,
  both through synonyms. On the reference inputs only scientific names and synonyms
  link any record.
- **A non-numeric `ncbi_species_taxid`** was said to fail with a bare conversion error.
  miint reads GTDB's `none` as NULL, and any other value fails in `_create`, which
  names the inputs.
- **The pass's joins and per-rank scans** could be fewer. The pass takes about 0.2 s.
- **`ltp_assignment`'s column-by-column `CASE`** could be a `UNION ALL`. It follows the
  polyphyletic pass's `name_assignment`.

**Recorded for later work:** GTDB's `ncbi_species_taxid` comes from NCBI at the time of
the GTDB release, and the names from the taxdump given, so the link depends on the
two being of similar date.
- On the reference inputs, 290 type genomes (282 taxids) have a taxid that the
  taxdump (September 2024) lacks. NCBI's merged list renames only 2 of them; the rest
  are newer than the taxdump.
- No record loses a link to this: only one LTP binomial names one of these genomes'
  species, and that record links through another genome.
- With a taxdump much newer or older than the GTDB release, records could miss their
  type genomes without notice. Mapping both sides through NCBI's merged list, and
  logging the type genomes whose taxid the taxdump lacks, would address it.

### M10: qc_failed policy

*Status: done (2026-11-13); reviewed and approved. Plan: required; approved
2026-11-13. The plan is below, followed by the result and the review.*

- **Goal:** settle what GTDB's `qc_failed` file, and GTDB records with only a domain,
  contribute (D1's source, D11; Q12).
- **Decided (Q12, 2026-11-13),** after the measurements below:
  - **`qc_failed` is dropped.** miintax no longer reads it. GTDB failed these genomes'
    QC and no longer classifies them, and the few lineages it gives are stale.
  - **A GTDB record with only a domain,** from any input, is neither written to the
    primary file nor used as a nearest genome. The rule holds for any release; on r232
    every such record is in `qc_failed`.

#### M10 plan

##### Measured on M9's build of the reference inputs

- **`qc_failed` in r232:** 151,024 rows, 151,015 of them with only a domain. The 9
  with a lineage hold its stale labels:
  - `c__Symbiobacteriia`, which the metadata no longer has, with `o__Symbiobacteriales`
    under it; the metadata puts that order under `c__Sulfobacillia`;
  - 5 species the metadata lacks.

  Releases differ: in r226, D1 counted 1,216 species labels involving `qc_failed`.
- **In the tree:** 825 `qc_failed` genomes are tips. 824 have only a domain, and are
  written as `d__Bacteria; p__; …` (D11); one, G003242275, has a lineage.
- **As nearest genomes:** a genome with only a domain is the nearest genome of 179 LTP
  records. It carries no label to agree with, so it blocks 39 placements.
- **The metadata** has no record with only a domain.
- **D1:** the two *Symbiobacterium* genus ties (AB361629, AB455238) come from
  `qc_failed`'s stale class.

##### The expected result, measured on a build without `qc_failed`

- **`miintax diff` against M9:**
  - primary: 29,625 lines become 28,800. The 825 `qc_failed` lines go, and 13 LTP
    lines change (phylum 1, family 7, genus 5), exact → phylogenetic 11 and
    ncbi_synonym → phylogenetic 2. None of the 13 has a type genome: 12 go from a
    family or order name match to a genus placement, and 1 from domain to family.
  - secondary: 8 lines change (order 1, family 7).
- **`name_assignment`** changes for 25 records, all tips; the type strain hides 12 of
  them.
- **I1:** 25 labels become 24 (family 1, genus 23). `g__Limnohabitans` no longer
  violates it, and the details of `g__Mesorhizobium` and `f__Bacillaceae` change.
- **Type strains:** the outcomes don't change (used 16,962, name_deeper 120,
  contradicted 15). The tree conflicts become phylum 12, class 5, order 30, family 70,
  genus 1,366, species 8,296 (from order 29, family 64, genus 1,329, species 8,216):
  records whose nearest genome had only a domain now have one with labels.
- **D1:** the two species-level ties left, *Tabrizicola aquatica* (HQ392507, exact)
  and *Pseudopuniceibacterium antarcticum* (MT576554, synonym), both take their type
  strain. The genus-level ties are synonyms (D3, M11). So D1 no longer affects the
  output on the reference inputs; the tie-break rule stays.
- **D11:** fixed.

##### Parity: the set *Q*

*Q* is excluded with *U*, *A*, *P* and *T* (§5.3).
- ***A*** = 350. The two *Symbiobacterium* records leave. AINS01000034 joins: with the
  genome that had only a domain gone, its placement lands in a clade mixing pieces of
  its label.
- ***P*** = 547. 23 records leave, because their placement now equals pltax's; one
  moves to *A*; 2 join.
- ***T*** = 2,907. AF003930 leaves: its name-and-tree lineage now equals its type
  strain's.
- *U* ⊆ *A* still holds.

##### Changes

- **`miintax/sources.py`:**
  - `load_gtdb(con, metadata)` loses its `qc_failed` parameter, with the reader of
    `qc_failed`, its `'failed'` subset, its NULL type columns and its Actinomycetia
    rename. `subset` is the domain.
  - `gtdb_lineage` leaves out records with only a domain: those with no label below the
    domain. They stay in `gtdb_raw`, as read, and their number is logged. Leaving them
    out of `gtdb_lineage` keeps them out of every pass and of the primary file; with no
    label below the domain, they gave the exact pass and the polyphyly table nothing.
  - `load_gtdb_release` reads only the metadata, so miint doesn't download `qc_failed`.
- **`miintax/db.py`:** `read_gtdb_qc_failed` is no longer a required miint function.
- **`miintax/pipeline.py`:** `build()` loses `gtdb_qc_failed`.
- **`miintax/cli.py`:** `--gtdb-qc-failed` is removed, so argparse rejects it as an
  unrecognized argument (exit 2).
- **Docs:** `typestrain.py`'s mention of `qc_failed`; CLAUDE.md's and README's build
  commands; DESIGN.md's tables, inputs, D1, D11 and §5.3.

##### Tests

- **New:**
  - `test_sources`: a metadata record with only a domain, written `d__Bacteria` or with
    empty tags (`d__Bacteria;p__;…;s__`), is in `gtdb_raw`, not in `gtdb_lineage`, and
    is logged.
  - the tiny build: its genome with only a domain gets no primary line, and isn't
    AB000002's nearest genome.
- **Removed, with permission, because they test `qc_failed` only:**
  - `test_sources`: `test_load_gtdb_without_qc_failed` and
    `test_actinomycetia_is_corrected_once_and_only_in_qc_failed`;
  - `test_cli`: the case "--gtdb-qc-failed needs --gtdb-metadata", and
    `--gtdb-qc-failed` in the help test's list;
  - `test_output`: the case "gtdb_qc_failed needs gtdb_metadata".
- **Expected values that change:**
  - **The tiny build** (`tests/input_files.py`): its `qc_failed` genome G000000003,
    classified to phylum, becomes a metadata genome with only a domain. BUILD_PRIMARY
    loses its line, and `test_cli`'s counts of `taxonomy_primary` and `provenance` rows
    go from 4 to 3.
  - **`test_sources`:** the subset test loses its `'failed'` row, and the type-column
    test its `qc_failed` rows. The fixtures stop passing `qc_failed`; a release
    directory still holds a `qc_failed` file, which isn't read.
  - **`test_releases`:** a release shortcut reads the two metadata files, and
    `qc_failed` is no longer downloaded into the cache.
  - **`test_parity_sources`:** `gtdb_lineage` has 901,341 rows (was 1,052,365), each
    equal to pltax's row for the same id.
  - **`test_parity_build`,** with *Q* excluded:
    - sizes (350, 547, 2,907), for *A*, *P* and *T* (was 351, 569, 2,908);
    - primary `(28,800, 29,625, 2,777, 3,602, 26,023, 0, 0, 0, True)` (was
      `(29,625, 29,625, 2,791, 2,791, 26,834, 0, 0, 0, True)`);
    - secondary `(2,591, 4,897, 309, 2,615, 2,282, 0, 0, 0, True)` (was
      `(2,591, 4,897, 322, 2,628, 2,269, 0, 0, 0, True)`);
    - provenance: 11,177 GTDB genomes (was 12,002), and 28,800 primary lines (was
      29,625);
    - by method: exact 2,541, ncbi_synonym 131, phylogenetic 648 (was 2,552, 133,
      635); type_strain 16,962 and none 4 unchanged;
    - tree conflicts as above.
  - **`test_parity_invariants`:** I1 24 (family 1, genus 23), all 24 involving the
    secondary file; within one file (11, 0), unchanged; `f__Bacillaceae`'s detail
    `o__Bacillales (primary 69, secondary 1); o__Caryophanales (secondary 23)`. ref1's
    baseline doesn't change.
  - **Unchanged:** `test_parity_exact`, `test_parity_phylo` and `test_parity_lineage`.
    They read pltax's GTDB tables, `qc_failed` included, to check the passes and the
    parser against pltax's components.
- **Exit:** the invariant report, and `miintax diff` against M9 with every changed line
  explained, as above.

##### Process

Red, green and refactor, one commit each, stopping after each; `/code-review medium`;
the user's review; the squash into `M10: qc_failed policy`, keeping this plan's commit
separate; `main` fast-forwarded; then ask about pushing.

#### M10 result

Implemented as the plan says: red `bd47a91`, green `88a56e2`, then refactor.

- **The reference build** is byte-identical to the build without `qc_failed` that the
  plan measured, so every number in the plan holds. The build logs "records with only
  a domain, left out: 0" for r232's metadata.
- **`miintax diff` against M9** (exit 1):
  ```
  primary: 29,625 lines -> 28,800 lines; 0 added, 825 removed, 13 changed
    changed by rank: phylum 1, family 7, genus 5
    changed LTP lines by method: exact -> phylogenetic 11, ncbi_synonym -> phylogenetic 2
  secondary: 2,591 lines -> 2,591 lines; 0 added, 0 removed, 8 changed
    changed by rank: order 1, family 7
    changed LTP lines by method: exact -> phylogenetic 6, ncbi_synonym -> phylogenetic 2
  ```
- **`miintax check`** (exit 1): I1 is violated by 24 labels (family 1, genus 23), among
  them `f__Bacillaceae: o__Bacillales (primary 69, secondary 1); o__Caryophanales
  (secondary 23)`. I2–I4 hold.
- **An old command** with `--gtdb-qc-failed` fails with "unrecognized arguments:
  --gtdb-qc-failed" and creates nothing.
- **Cost:** `miintax build` takes 9.4–11.5 s. Its peak memory was 2.7, 3.2 and 3.7 GB
  over three runs: run-to-run variation, as M8's 2.8–3.0 GB and M9's single 2.2 GB
  reading suggest.

##### Deviations from the plan

- **The tiny build** keeps G000000003, classified to phylum, now as a metadata genome,
  and gains G000000004, with only a domain, beside AB000002. The plan had made
  G000000003 the domain-only genome, which would have changed BUILD_PRIMARY, two
  counts, and the CLI's diff-report test: the only CLI test of a changed line with its
  rank. So none of those values changed.
- **Tests added:**
  - `--gtdb-qc-failed` is a usage error, so the option's removal has a test;
  - *Q*'s size, 151,024, is asserted with *A*, *P* and *T*;
  - in green, a record with an empty phylum but a species is kept: only a record with
    no label below the domain is left out. It kills the mutant that read "only a
    domain" as "no phylum".
- **Removed with the Actinomycetia rename:** an assertion that the `qc_failed`
  genome's class was renamed.
- **Defect tags:** `test_exact`'s D1 tag is removed, since M10 settles D1, and its D3
  tag now names M11, where M9 moved D3.

##### Mutation checks

Each mutant ran against the unit tier; all were killed.

| Mutant | Tests failed |
|---|---|
| records with only a domain kept | 11 |
| records missing any rank left out | 11 |
| only a missing phylum taken as only a domain | 1 |
| judged on the parsed lineage (review) | 1 |
| the duplicate check after the deletion (review) | 1 |
| no log of the records left out | 3 |
| the release shortcut reading `qc_failed` too | 2 |
| `--gtdb-qc-failed` accepted and ignored | 1 |

The counts are after the review's fixes.

##### Tests

**337 pass on all tiers, in 125 s.** The unit tier has 316 passed and 21 skipped, in about 22 s.

#### M10 review

`/code-review medium` on `c975121..868f2d8` (red, green and refactor; 2026-11-13): 9
findings, each checked.

**Fixed,** with review red and green commits:
- **A record whose labels don't parse was left out as if it had only a domain.** The
  rule looked at the parsed lineage, where a label failing the label pattern (a
  phylum with a space) is NULL. It now looks at the lineage as GTDB wrote it, and
  leaves out only a record with no label below the domain. Such a record is kept, as
  before M10.
- **A duplicated G-id passed when one copy had only a domain,** because that copy was
  deleted before the duplicate check. The check now runs first, so every duplicate
  fails, as M8 decided.
- **Smaller fixes:**
  - the deletion counts its own rows instead of a second scan;
  - `gtdb_type_designation_ncbi_taxa` is cast to VARCHAR again, as at M9; miint reads
    every column as VARCHAR, so nothing changes;
  - `tests/reference.left_out` no longer leaves out a `qc_failed` genome that is also
    in the metadata (none in r232), whose metadata line must still match;
  - two test docstrings no longer cite `qc_failed` as a source, and two over-long lines
    are rewrapped.

**Dismissed:**
- **The parity set's domain-only rule** is written separately in
  `tests/reference.py`, as a pattern on the raw string. Sharing miintax's code would
  check the rule against itself; where the two disagree, the parity test fails, which
  is the point.
- **Leaving records out by deleting from `gtdb_lineage`** rather than filtering its
  source: the duplicate check has to see every record first, and the deletion sits
  where the table is built, so no later stage sees the records it removes.

No output changed on the reference inputs: r232's metadata has no record with only a
domain either way.

### M11: Consensus parent and a consistent secondary file

*Status: done (2026-11-17); reviewed and approved, with an addendum from the review (a
split genus's piece in the secondary file, decided 2026-11-17). Plan: required;
approved 2026-11-13, and its expected values on 2026-11-16; the addendum and its values
on 2026-11-17. The plan is below, followed by the result, the review and the
addendum.*

- **Goal:** a plain build of the reference inputs passes its invariants, keeping LTP's
  information. At M10 every reference build violates I1 for 24 labels, all through the
  secondary file, so `miintax build` needs `--allow-violations` and no build can be a
  release (D2, D9).
- **Decided (2026-11-13):**
  1. **The consensus parent (D2).** An LTP record of a genus GTDB splits, which its
     names and the tree leave above genus, takes GTDB's consensus parent: the ranks
     that all GTDB genomes of the genus share. It is part of the polyphyletic pass,
     before the type-strain pass, so a type strain still comes first. Example: GTDB's
     *Tumebacillus* and *Tumebacillus_A* both sit in o__Tumebacillales;
     f__Tumebacillaceae, while LTP files the genus in f__Alicyclobacillaceae, where
     the name match took it.
  2. **The secondary file is a consistent taxonomic system with the primary (D9),**
     and keeps LTP's information. In the user's words: "the secondary taxonomy should
     obviously be a consistent taxonomic system with the primary", and "when LTP has a
     species and/or genus name that is not in GTDB (which is plausible as there are a
     lot of type strains without genomes), then we still need to make sure we retain
     the information from LTP."
  3. **D3 and D16 for the records without a type genome stay as they are,** recorded
     for the later correctness work. M9 had moved them here.

#### M11 plan

##### Measured on M10's build of the reference inputs

- **The secondary file** has 2,591 lines. It holds each LTP record whose final lineage
  stops above species, with each missing rank filled with the base name from LTP's own
  lineage. The final lineages stop at genus 1,952 times, family 502, order 82, class 42
  and phylum 13. Of the labels filled above species, 226 sit under GTDB's own parent,
  65 are GTDB labels under another parent, and 553 are new to GTDB.
- **51 lines put a label GTDB uses under a parent GTDB doesn't give it:**
  - the first such label is a family in 23 and a genus in 28;
  - by the final lineage's method and rank: phylogenetic at class 23, exact at order 14,
    exact at family 8, exact at class 3, ncbi_synonym at order 2, type_strain at
    family 1;
  - 47 of the 51 have a genus GTDB splits.

  Leaving the 51 out would take I1 from 24 to 0, and lose their LTP names.

##### The rules

**The consensus parent (D2),** in the polyphyletic pass (`miintax/phylo.py`), as the
last step of `name_assignment`:
- **`genus_consensus(genus, rank, lin)`:** for each GTDB genus base name, the most
  specific rank above genus at which all GTDB genomes with that base name, in every
  piece, share one label, suffix included, as they do at every rank above it. `lin` is
  their lineage cut below that rank. Both are NULL when the genomes don't share a
  domain.
  - On r232: 36,646 genera, 438 of them split. The split genera share a family 406
    times, an order 17, a class 10, a phylum 2 and only a domain 3.
- **It applies to** an LTP record whose name-and-tree lineage has no genus, and whose
  LTP genus base name GTDB splits (`polyphyly` at genus).
- **The record's lineage is compared with the consensus** at the ranks both have,
  suffixes included:
  - they agree, and the consensus is deeper: the lineage is **extended** to the
    consensus;
  - they conflict, and the lineage came from a name match (exact or ncbi_synonym) or
    from nothing: it is **replaced** by the consensus;
  - they conflict, and the lineage is a tree placement: it is kept. The tree is
    evidence about this record; the consensus is only about its genus;
  - otherwise, it is kept.
- **Provenance:** an extended or replaced record gets method `consensus`, the
  consensus rank, `n_alternatives` 1 (no choice is made among lineages) and no
  `matched_gtdb_id`.

**The secondary file (D9),** in `miintax/output.py`:
- **It starts from today's line:** the final lineage, each missing rank filled with the
  base name from LTP's own lineage.
- **`gtdb_labels(rank, label, lin)`:** each label GTDB uses, at each rank, as a GG2
  line writes it (with its suffix; at species, the genus and the epithet), with its
  GTDB lineage cut below it. It is built from every GTDB record, where the secondary
  file is built.
  - On r232: 2 domains, 197 phyla, 645 classes, 2,351 orders, 6,747 families, 37,503
    genera and 199,923 species.
  - **No label has two lineages above it,** in r232. The anchor relies on this, so the
    build checks it, and fails naming the labels if one has.
- **The anchor** is the most specific filled rank whose label, as written, GTDB uses at
  that rank.
- **With an anchor,** the line is GTDB's lineage down to the anchor, suffixes included,
  then LTP's names below it. Each label below the anchor is new to GTDB at its rank, so
  a genus or species with no genome in GTDB keeps its LTP name.
- **Without an anchor,** when every filled label is new to GTDB, the line is today's.
- **The line is left out** when the anchor's GTDB lineage contradicts the record's own
  primary line at a rank both have. LTP's name is then somewhere else in GTDB than the
  evidence puts the record, and writing it would give that name two parents.
- **Unchanged:** only complete lines, with all seven ranks, are written, and only for
  tree tips.
- **Logged:** the lines anchored, by the anchor's rank, and the lines left out.

##### The expected result, measured with a prototype

The prototype applies these rules by replacing miintax's own functions (in the
scratch directory, not the repository) and builds the reference inputs.

- **I1–I4 all hold,** so a plain build passes, and the reference inputs no longer need
  `--allow-violations`.
  - The consensus parent alone fixes 22 of the 24 labels.
  - The anchor fixes `f__Bacillaceae`: 9 lines had it under LTP's o__Caryophanales.
  - Leaving AF125581's line out fixes `g__Mycoplasma` (below).
  - The anchor alone, without the consensus parent, also reaches I1 0, but leaves 9
    lines out: AF125581, and 8 of the 9 records the consensus parent replaces.
- **`miintax diff` against M10:**
  ```
  primary: 28,800 lines -> 28,800 lines; 0 added, 0 removed, 56 changed
    changed by rank: order 23, family 33
    changed LTP lines by method: exact -> consensus 40, phylogenetic -> consensus 14, ncbi_synonym -> consensus 2
  secondary: 2,591 lines -> 2,590 lines; 0 added, 1 removed, 65 changed
    changed by rank: order 32, family 33
    changed LTP lines by method: exact -> consensus 40, phylogenetic -> consensus 14, phylogenetic -> phylogenetic 9, ncbi_synonym -> consensus 2
  ```
- **The consensus parent** applies to 792 records: 177 are extended, 19 replaced, one
  conflicting placement is kept, and 595 are kept because the consensus is no deeper.
  Of the 196 changed, 130 then take their type strain. One more keeps the consensus,
  which agrees with its type genomes and goes deeper (name_deeper). So 66 records end
  with method `consensus`, at family 62 and at class 4. The 56 tree tips among them are
  all at family:
  - **extended** (47 tips): an exact order match 28 times, a placement at class 14, an
    exact class match 3, a synonym order match 2. Example: AB971838 (*Halobacillus*),
    placed in c__Bacilli, becomes o__Bacillales; f__Halobacillaceae.
  - **replaced** (9 tips), every one an exact family match through LTP's own family
    label:
    - AB245375, JX233496 and KP050358 (*Tumebacillus*): o__Alicyclobacillales;
      f__Alicyclobacillaceae becomes o__Tumebacillales; f__Tumebacillaceae;
    - Y14580 (*Ammoniphilus*): o__Paenibacillales; f__Paenibacillaceae becomes
      o__Aneurinibacillales; f__RAOX-1;
    - X75788 and AF104215 (*Caloramator*): f__Clostridiaceae becomes
      f__Caloramatoraceae;
    - AB298756 (*Anaerotignum*): f__Lachnospiraceae becomes f__Anaerotignaceae;
    - HF558386 (*Hungatella*): o__Clostridiales; f__Clostridiaceae becomes
      o__Lachnospirales; f__Lachnospiraceae;
    - Y16716 (*Natronincola*): o__Clostridiales; f__Clostridiaceae becomes
      o__Peptostreptococcales; f__Natronincolaceae.
  - **the kept placement:** KY462210 (*Metabacillus*), placed in f__Bacillaceae_H where
    the consensus is f__Bacillaceae. Its type strain decides it.
  - **The type-strain pass doesn't change:** no record's outcome or tree conflict
    moves (used 16,962, name_deeper 120, contradicted 15).
- **The secondary file:** 2,590 lines. 65 are anchored at species (none changes), 264
  at genus (5 change) and 5 at family (4 change); 2,256 have no anchor.
  - **The 9 lines the anchor changes** are LTP records in Bacillaceae whose final
    lineage stops at class. LTP files Bacillaceae under Caryophanales, GTDB under
    Bacillales, so o__Caryophanales becomes o__Bacillales, and LTP's genus and species
    stay. Anchored at family: EU281853 (*Alkalilactibacillus ikkensis*), KC404830,
    KF933847 and KY427816, whose genera GTDB lacks. Anchored at g__Bacillus: AM503357
    (*Bacillus isabeliae*), DQ465405, LC036257, MH454613 and Z26939.
  - **The other 56 changed lines** are the records the consensus parent changes.
  - **One line is left out:** AF125581, *Mycoplasma arginini*. Its type strain puts it
    in f__Metamycoplasmataceae (type_strain at family), and GTDB's g__Mycoplasma, the
    label LTP's genus writes, is in f__Mycoplasmataceae. Its line would have put
    g__Mycoplasma under two families. The plan expected no line left out once the
    consensus parent applied; this record isn't one it changes, since its name match
    agrees with its genus's consensus, o__Mycoplasmatales.
- **Parity** (§5.3):
  - *P* grows from 547 to 671: the 124 records outside *A* whose name-and-tree lineage
    the consensus parent changes. The polyphyletic pass now includes the consensus
    parent, and `test_parity_phylo` explains each difference.
  - *A* (350), *T* (2,907) and *Q* (151,024) don't change, and *U* ⊆ *A* still holds.
  - Every line the anchor changes, and AF125581, is in *P*, so the parity test can't see
    the anchor; its unit tests and I1 pin it.

##### The conflicting build

`tests/input_files.write_conflict_inputs`, which the CLI and invariant tests use for a
build that violates I1, no longer violates it: its record AB000009, filed by LTP in
Bacillaceae under Caryophanales, matches only o__Caryophanales, and GTDB's
f__Bacillaceae is under o__Bacillales, so its secondary line is left out. That case
becomes a unit test of the rule.

The proposed replacement violates I1 the way the rules still allow: **LTP files one
genus under two families, and GTDB lacks the genus,** so nothing anchors it. LTP
10_2024 files 12 genera under two families, *Spirosoma* under Spirosomaceae and
Spirosomataceae among them, though GTDB has each of those 12.
- GTDB: G000000001 (*Bacillus subtilis*, o__Bacillales; f__Bacillaceae) and
  G000000003 (*Planococcus citreus*, o__Caryophanales; f__Planococcaceae).
- LTP: AB000009 *Quasibacillus rarus* in Bacillales; Bacillaceae, and AB000010
  *Quasibacillus alter* in Caryophanales; Planococcaceae. Each matches its family
  exactly.
- Tree: `((G000000001:0.1,AB000009:0.1):0.1,(AB000010:0.1,G000000003:0.1):0.1)root;`
- Measured with the prototype:
  ```
  CONFLICT_PRIMARY
  AB000009	d__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; f__Bacillaceae; g__; s__
  G000000001	d__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; f__Bacillaceae; g__Bacillus; s__Bacillus subtilis
  AB000010	d__Bacteria; p__Bacillota; c__Bacilli; o__Caryophanales; f__Planococcaceae; g__; s__
  G000000003	d__Bacteria; p__Bacillota; c__Bacilli; o__Caryophanales; f__Planococcaceae; g__Planococcus; s__Planococcus citreus
  CONFLICT_SECONDARY
  AB000009	d__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; f__Bacillaceae; g__Quasibacillus; s__Quasibacillus rarus
  AB000010	d__Bacteria; p__Bacillota; c__Bacilli; o__Caryophanales; f__Planococcaceae; g__Quasibacillus; s__Quasibacillus alter
  ```
  The violation: I1, `g__Quasibacillus`, `f__Bacillaceae (secondary 1); f__Planococcaceae
  (secondary 1)`.

##### Tests

- **New:**
  - `test_phylo`: the consensus parent extends a name match; replaces a conflicting
    name match, and a record with no match; extends an agreeing placement; keeps a
    conflicting placement; leaves alone a record with a genus, and one whose genus GTDB
    doesn't split; `genus_consensus`'s rank, including a genus whose pieces share only
    an order; and the provenance of a consensus row.
  - `test_typestrain`: a used type strain still comes before the consensus parent.
  - `test_output`: the anchor at genus and at family; no anchor, giving today's line;
    GTDB's suffixes above the anchor; LTP's names below it, for a genus with no genome;
    a line left out (the old conflicting build's AB000009) beside one corrected (its
    lineage stopping at class); the check that no GTDB label has two lineages above it;
    the logging.
- **Expected values that change** (permission asked with this plan):
  - **The conflicting build** (`tests/input_files.py`), replaced as above.
    - `test_cli`: the violation becomes `g__Quasibacillus` (genus 1), with
      CONFLICT_PRIMARY and CONFLICT_SECONDARY above. `check` reports
      `violated by 1 label (genus 1)` and
      `  g__Quasibacillus: f__Bacillaceae (secondary 1); f__Planococcaceae (secondary 1)`.
      The diff from the tiny build: `secondary: 1 line -> 2 lines; 2 added, 1 removed,
      0 changed` (was 1 added), and 9 detail lines (was 8). The primary summary and
      G000000003's changed line stay.
    - `test_invariants`: the violation `("I1", None, None, "g__Quasibacillus",
      "f__Bacillaceae (secondary 1); f__Planococcaceae (secondary 1)")`, and the warning
      `I1 each label has one parent: violated by 1 label (genus 1)`.
  - **`test_parity_build`:**
    - sizes (350, 671, 2,907, 151,024) for *A*, *P*, *T*, *Q* (*P* was 547);
    - primary `(28,800, 29,625, 2,800, 3,625, 26,000, 0, 0, 0, True)` (was 2,777,
      3,602, 26,023 in the middle);
    - secondary `(2,590, 4,897, 331, 2,638, 2,259, 0, 0, 0, True)` (was 2,591, 309,
      2,615, 2,282); the docstring's 2,306 lines fewer than ref1's becomes 2,307;
    - by method: exact 2,491, ncbi_synonym 129, phylogenetic 634, consensus 66 (was
      2,541, 131, 648 and none); type_strain 16,962 and none 4 stay;
    - the fixture writes its files without `allow_violations`.
  - **`test_parity_invariants`:** the reference build's baseline becomes "every
    invariant holds": I1 0, and its files are written without `allow_violations`. The
    assertions on the 24 labels, `within` (11, 0) and `f__Bacillaceae`'s detail go.
    ref1's baseline doesn't change.
  - **`test_parity_phylo`:**
    - a new category, the consensus parent: 201;
    - same 19,268 (was 19,392); the tree conflicts with the name 431 (was 481); placed
      at another rank 44 (was 71). Placed in another piece (10) and the tree replaces a
      genus synonym (17) stay. 77 of the 201 were in the two categories that shrink:
      pltax placed them, and miintax's placement or name match is now extended or
      replaced. The other 124 matched pltax before;
    - by method in `name_assignment`: exact 17,048, ncbi_synonym 1,224, phylogenetic
      1,809, consensus 201 (was 17,212, 1,234, 1,836); none 4 stays. On pltax's tables
      the consensus parent extends 145 exact matches, 10 synonym matches and 27
      placements, and replaces 19 exact matches;
    - the per-rank and type-strain agreement tests don't change: they read
      `phylo_candidates` and `phylo_assignment`.
  - **Unchanged:** the tiny build, `test_parity_exact`, `test_parity_lineage` and
    `test_parity_sources`. With the prototype installed, exactly these 11 tests fail
    and the other 328 pass.
- **Refactor:**
  - DESIGN.md: the result, the tables, the provenance method `consensus`, §4.6, §5.3,
    §5.4, D2 and D9 fixed, D3 and D16 recorded for the later correctness work.
  - CLAUDE.md and README: builds no longer need `--allow-violations`.
  - `test_exact`'s tag `# pltax defect D3: changes in M11` needs new wording, since D3
    for the records without a type genome is now recorded for later; the user words it.
  - Mutation checks: each branch of the consensus rule, the anchor's rank, GTDB's
    suffixes against LTP's base names, the left-out condition and the uniqueness check.
- **Exit:** the invariant report, and `miintax diff` against M10, with every changed line
  explained, as above.

##### Process

Red, green and refactor, one commit each, stopping after each; `/code-review medium`;
the user's review; the squash into `M11: Consensus parent and a consistent secondary
file`, keeping this plan's commit separate; `main` fast-forwarded; then ask about
pushing.

#### M11 result

Implemented as the plan says: red `76d1d8a`, green `54a0e69`, then refactor.

- **The reference build** exits 0 without `--allow-violations`, and its files are
  byte-identical to the prototype's, so every number in the plan holds. It logs:
  ```
  polyphyletic pass: consensus parent: extended: 177
  polyphyletic pass: consensus parent: placement kept: 1
  polyphyletic pass: consensus parent: replaced: 19
  taxonomy_secondary: lines anchored to a GTDB label at species: 65
  taxonomy_secondary: lines anchored to a GTDB label at genus: 264
  taxonomy_secondary: lines anchored to a GTDB label at family: 5
  taxonomy_secondary: lines left out, GTDB placing their LTP label elsewhere: 1
  invariants: all hold
  ```
- **`miintax check`** exits 0: I1–I4 hold.
- **`miintax diff` against M10** (exit 1) is the plan's: 56 primary lines change, and in
  the secondary file 65 change and AF125581's goes.
- **Cost,** against M10's code on the same machine at the same time: the build takes
  11.7–11.9 s (M10: 11.2–11.3 s), and its peak memory was 3.98–4.21 GB over four runs
  (M10: 3.70–3.74 GB over two). Building `gtdb_labels` from GTDB's distinct lineages
  didn't lower it, so that change was dropped.

##### Deviations from the plan

- **A third table, `secondary_fill`,** keeps each completed line with its anchor's rank
  and whether it is left out, for inspection: `SELECT * FROM secondary_fill WHERE
  left_out` finds AF125581. The log reads from it. The plan named only
  `genus_consensus` and the label table.
- **`gtdb_labels` is built in `output.py`,** with the secondary file; the plan left the
  choice to green.
- **Tests added in green,** for mutants that survived it:
  - a name match that agrees with the consensus and goes as deep, or deeper, stands
    (595 records on the reference inputs);
  - a rank all of a genus's genomes leave empty isn't one they share, or the consensus
    would have a gap;
  - a primary line that differs from the anchor's GTDB lineage only in a suffix (fF
    against fF_A) leaves the secondary line out.
- **No separate test that the consensus parent leaves a record with a genus alone:**
  `test_a_genus_synonym_match_stands_where_the_tree_disagrees` fails if it doesn't.
- **Tests that passed at red,** pinning behavior that doesn't change: a line with no
  anchor, the conflicting placement kept, and the new conflicting build, which violates
  I1 under M10's code too.
- **Refactor:** one helper, `lineage.conflicts(a, b)`, says whether two lineages both
  have a rank and differ there, in label or suffix. The consensus parent and the
  secondary file share it.
- **Tests run in parallel** (§5.1; the user, 2026-11-16), with pytest-xdist, and the
  unit tier's budget is now under 10 s in parallel. Serially it took 25.6–27.7 s at
  green, over the 25 s budget.
- **`test_exact`'s D3 tag** now reads "open for records without a type genome; recorded
  for the later correctness work" (the user's wording, 2026-11-16).

##### Mutation checks

Each mutant ran against the unit tier, after the review's fixes.

| Mutant | Tests failed |
|---|---|
| the consensus never applied | 10 |
| a conflicting placement replaced | 1 |
| a conflicting name match kept | 3 |
| an agreeing lineage never extended | 9 |
| extended at equal depth too | 2 |
| conflicts ignore suffixes (`lineage.conflicts`) | 2 |
| applied to records with a genus | 1 |
| the shared rank ignores suffixes (`lineage.shared_rank`) | 2 |
| the shared rank counts a rank all leave empty | 1 |
| `shared_rank`'s check of its ranks removed (review) | 2 |
| `n_alternatives` carried over | 2 |
| the matched genome kept | 1 |
| never anchored | 5 |
| the least specific anchor | 1 |
| GTDB's suffixes dropped above the anchor | 2 |
| GTDB's lineage below the anchor too | 4 |
| nothing left out | 2 |
| the uniqueness check removed | 1 |
| labels matched without their suffixes | 20 |
| anchors not logged | 1 |
| lines left out not logged | 2 |
| the split condition dropped | 0, equivalent |
| the final lineage's ranks allowed as the anchor | 0, equivalent |

The two equivalent mutants can't change any output:
- **The split condition:** a genus GTDB has without splitting it always matches by
  name, at genus or below, so a record whose genus GTDB has but doesn't split never
  lacks a genus.
- **The final lineage's ranks as the anchor:** the final lineage is GTDB's lineage cut
  at its rank, so anchoring at its last rank gives the line as before.

##### Tests

**364 pass on all tiers, in 38 s in parallel** (131–134 s serially at green). The unit
tier has 343 passed and 21 skipped: 6.4 s in parallel, about 27 s serially.

#### M11 review

`/code-review medium` on `6330e6f..9c4cfd0` (plan, red, green and refactor;
2026-11-16): 9 findings, each checked against the code and the reference build.

**Fixed,** with review red and green commits:
- **The consensus parent's cases are kept,** in `consensus_cases(id, rank, lin,
  outcome)`, built once; the log and the update read it. A placement the consensus
  left alone was visible only in the log. On the reference inputs: extended 177,
  replaced 19, placement kept 1 (KY462210), and 595 that agree and are as deep.
- **One copy of the shared-rank SQL:** `lineage.shared_rank(source, key, ranks)` gives
  the most specific rank at which a group's lineages all have a label and one lineage.
  The type-strain pass and `genus_consensus` both used to write it out. It refuses
  ranks that don't run from domain down, since it finds the rank by its position.
  `each_rank` takes the ranks to run over.
- **The parallel tests' memory, stated exactly:** a file's parity builds run one at a
  time, but different files' builds run at once, 13.7 GB in all, measured over 14
  workers without swapping (§5.1). The docs also say pytest needs pytest-xdist, from
  the `dev` extra; without it, pytest stops with "unrecognized arguments: -n --dist".

Every pass table, and both files, are identical to green's.

**Dismissed:**
- **A GTDB label with two lineages fails the build,** rather than not anchoring it.
  The plan decided this: the anchor relies on one lineage per label, and the rule is
  to fail loudly. It holds for r232.
- **An extended placement gets `n_alternatives` 1 and no matched genome.** The plan
  decided this: the consensus, from every genome of the genus, settles the choice the
  placement's clade left open. `phylo_assignment` keeps the placement's genome and
  count, and *A* stays 350.
- **Each worker hashes the parity files it reads:** all tiers take 38 s in parallel,
  against 131 s serially.
- **pytest needs pytest-xdist:** stated in the docs (above); without it pytest stops
  at once, naming `pyproject.toml`.

**Decided by the user (2026-11-17):** where GTDB has an LTP genus only in suffixed
pieces, the secondary file should give the most likely suffixed name, where one can be
found, rather than LTP's unsuffixed name. The review found 18 such secondary lines on
the reference inputs, for 4 genera: *Actinomadura* 14 (`g__Actinomadura` under
f__Streptosporangiaceae, where GTDB has *Actinomadura_C*, *_D* and *_E*),
*Spirochaeta* 2, *Sphingorhabdus* 1, *Natronincola* 1. I1 holds for them, since the
label has one parent, but tax2tree would see a genus no GTDB genome carries. The user
then decided the rule, the fallback, and that it joins M11 before the squash: the
addendum below.

#### M11 addendum: a split genus's piece in the secondary file

*Plan: decided by the user on 2026-11-17, with its expected values and the set *S*
approved the same day. The plan is below, followed by the result and the review.*

- **Decided (the user, 2026-11-17):**
  1. **It joins M11,** before the squash.
  2. **The rule.** A secondary line's genus is filled from LTP. Where GTDB doesn't use
     that genus as written but has it in suffixed pieces, the line takes the one piece
     its final lineage allows. A piece is allowed when its GTDB lineage doesn't
     contradict the final lineage at any rank both have (`lineage.conflicts`, as for
     the anchor). The piece becomes the line's anchor, at genus: GTDB's lineage down
     to the piece, suffix included, then LTP's species, written with the piece's
     genus (`g__gK_A; s__gK_A sN`).
  3. **The fallback.** Where no piece is allowed, or more than one, the line keeps
     LTP's plain name, as M11 writes it.
- **Measured** with a read-only prototype on M11's reference build (job scratch,
  `suffix/`):
  - **GTDB r232 has 36 genera only in suffixed pieces,** with no plain `g__X`. 12 of
    them have LTP records, 153 in all. 118 of those have a type-strain genome, so
    GTDB's lineage for it says where the record belongs:
    - 48 sit in a piece of their own genus (all 15 *Thalassotalea*, for example);
    - 70 sit in another genus. 61 of these are *Actinomadura*: GTDB r232 files the
      genus's type species as *Spirillospora madurae*, and nearly all the genus with
      it.
  - **The candidate rules,** scored on those 118 records:

    | Rule | Of the 18 lines, changed | Of the 118, chosen | right |
    |---|---|---|---|
    | the only piece the final lineage allows (chosen) | 1 | 16 | 14 |
    | the piece the nearest genome carries | 0 | 36 | 27 |
    | the nearest genome's piece, else the only one allowed | 1 | 42 | 32 |
    | the piece with the most genomes | 18 | 118 | 23 |

    For the 118, the lineage allowed is their name-and-tree lineage
    (`name_assignment`), since their final lineage is the answer.
  - **The 18 lines:**
    - **AB936074, *Sphingorhabdus pacifica*,** takes a piece:
      `g__Sphingorhabdus; s__Sphingorhabdus pacifica` becomes
      `g__Sphingorhabdus_B; s__Sphingorhabdus_B pacifica`. GTDB has only that piece.
      NCBI's current name for the species is *Parasphingorhabdus pacifica*, a genus
      GTDB also has. That is a synonym question, left for the later correctness work
      with D3 and D16.
    - **The 14 *Actinomadura* lines** keep the plain name. Their final lineage
      allows all three pieces, which are in f__Streptosporangiaceae, and none of the
      pieces has a genome in the tree. 13 have a *Spirillospora* genome as their
      nearest genome; KY078844's is a *Caballeronia* genome.
    - **Y16716, *Natronincola histidinovorans*,** keeps the plain name: its lineage
      allows both pieces. It is the genus's type species (described as gen. nov., sp.
      nov.; from the literature, not the build) and has no genome, so by GTDB's own
      naming the plain name is right.
    - **AB598279 and M88722, *Spirochaeta*,** keep the plain name: none of the
      genus's four pieces is in their final family, f__Treponemataceae.
  - **Not affected:**
    - No rank above genus has a filled label that GTDB has only in pieces.
    - **Species are out of scope.** 39 lines have a species that GTDB has only as
      suffixed species. GTDB keeps the plain species name for the cluster holding the
      type strain, and every LTP record is its species' type strain, so a suffixed
      species is never the record's.
    - A line whose plain GTDB genus contradicts its final lineage is still left out,
      even if exactly one piece would be allowed. On the reference inputs that line is
      AF125581, *Mycoplasma arginini*, and five pieces would be allowed.
  - **The build:**
    - `miintax diff` against M11: the primary file is identical, and in the secondary
      file one line changes, AB936074's. I1–I4 hold.
    - The log's anchors at genus go from 264 to 265, and two lines are new:
      ```
      taxonomy_secondary: lines whose genus takes the one GTDB piece their lineage allows: 1
      taxonomy_secondary: lines keeping an LTP genus GTDB has only in pieces: 17
      ```
- **Tables:** `secondary_fill` gains a column, `piece`: whether the line's anchor is a
  piece this rule chose.
- **Expected values that change.** The whole suite, run against the prototype: 363
  pass and 1 fails, `test_parity_build`'s
  `test_the_build_matches_pltax_outside_the_excluded_ids`. AB936074's secondary line
  now differs from ref1's, by decision, and no excluded set holds it. Proposed: a
  sixth set, *S*, the ids whose secondary line takes a piece
  (`secondary_fill WHERE piece`), excluded from both files like the others:
  - the sets' sizes (*A*, *P*, *T*, *Q*): (350, 671, 2,907, 151,024) becomes
    (350, 671, 2,907, 151,024, 1), with *S* last;
  - primary: (28,800, 29,625, 2,800, 3,625, 26,000, 0, 0, 0, True) becomes
    (28,800, 29,625, **2,801**, **3,626**, **25,999**, 0, 0, 0, True);
  - secondary: (2,590, 4,897, 331, 2,638, 2,259, 0, 0, 0, True) becomes
    (2,590, 4,897, **332**, **2,639**, **2,258**, 0, 0, 0, True).

  The alternative keeps five sets and allows the one differing line: the secondary
  tuple's (0, 0) becomes (1, 1). The module docstring's "Four sets" is corrected
  either way: there have been five since M10.
- **Red:** `tests/test_output.py` gains
  `test_a_genus_gtdb_has_only_in_pieces_takes_the_one_its_lineage_allows`, on a new
  fixture. GTDB splits gK into gK_A in fG and gK_B in fH, has no plain gK, and has a
  third family, fF. L1, `dA;pA;cA;oG;<family>;gK;gK sN`, matches at its family, and its
  nearest genome carries none of these labels. Three cases:
  - **one piece allowed** (family fG): `…; f__fG; g__gK_A; s__gK_A sN`, with the
    anchor at genus and `piece` true; logs 1 piece taken and 0 plain names kept;
  - **two pieces allowed** (a third piece, gK_C, also in fG): `…; f__fG; g__gK;
    s__gK sN`; logs 0 and 1;
  - **no piece allowed** (family fF): `…; f__fF; g__gK; s__gK sN`, not left out;
    logs 0 and 1.

  At red, the first case fails on its line, and the other two only on the new log
  lines: their lines don't change. Checked against the prototype and today's code.
- **Green:** the rule, the column and the two log lines in `output.py`'s
  `_build_secondary_fill` and `_log_outputs`, with their docstrings.
- **Refactor:**
  - DESIGN: §4.4's `secondary_fill`, §5.3's *S*, D9's registry entry, and the
    addendum's result.
  - Mutants: no piece taken; a piece taken where two are allowed; the final lineage
    ignored; pieces considered where GTDB uses the genus as written; the piece's
    suffix dropped; each of the two log lines.
- **Then:** `/code-review medium` on the addendum's commits, the user's review, and the
  squash of all of M11.

##### M11 addendum result

Implemented as the plan says: red `eac689c`, green `ee0d02b`, then refactor.

- **The reference build** exits 0 without `--allow-violations`, and its files are
  byte-identical to the prototype's, so every number in the plan holds. It logs:
  ```
  taxonomy_secondary: lines anchored to a GTDB label at species: 65
  taxonomy_secondary: lines anchored to a GTDB label at genus: 265
  taxonomy_secondary: lines anchored to a GTDB label at family: 5
  taxonomy_secondary: lines whose genus takes the one GTDB piece their lineage allows: 1
  taxonomy_secondary: lines keeping an LTP genus GTDB has only in pieces: 17
  taxonomy_secondary: lines left out, GTDB placing their LTP label elsewhere: 1
  invariants: all hold
  ```
- **`miintax check`** exits 0: I1–I4 hold.
- **`miintax diff` against M11:** the primary file is identical. In the secondary file
  one line changes, AB936074's, to `g__Sphingorhabdus_B; s__Sphingorhabdus_B pacifica`.
- **Cost,** in three builds each, alternating with M11's code (`1fe034e`) on the same
  machine: 11.94–11.97 s and 3.97–4.12 GB peak memory, against M11's 11.91–11.96 s and
  3.85–4.05 GB. The ranges overlap, so the change costs nothing measurable.

###### Deviations from the plan

- **At red,** the two-pieces and no-piece cases failed one assertion earlier than
  planned: on `secondary_fill`'s missing `piece` column, before the log lines.
- **A fourth test case, added in refactor,** for a mutant that survived: GTDB also uses
  gK as written, so the plain label anchors the line, as in M11, and nothing is counted.
  Without it, considering pieces where GTDB uses the genus as written changed nothing
  the tests saw.
- **Refactor:** one helper, `_only_in_pieces(genus)`, says whether GTDB has a genus only
  in suffixed pieces. The fill and the log shared it, until the review computed it
  once, as the column `in_pieces`.
- **The anchor** is chosen with `QUALIFY row_number()`, the most specific candidate
  first, rather than M11's three `arg_max` calls. A rank has at most one candidate, a
  label as written or a piece, so there are no ties.

###### Mutation checks

Each mutant ran against the unit tier, after the review's fixes.

| Mutant | Tests failed |
|---|---|
| no piece taken | 1 |
| a piece taken where two are allowed | 1 |
| the final lineage ignored | 1 |
| pieces considered where GTDB uses the genus as written | 1 |
| the piece's suffix dropped | 1 |
| the pieces taken not logged | 5 |
| the plain names kept not logged | 5 |
| `in_pieces` ignores a genus the final lineage has (review) | 1 |
| the plain names kept counts the pieces taken too (review) | 1 |
| M11's anchor mutants, on the rewritten selection: never anchored | 6 |
| the least specific anchor | 1 |

M11's other secondary-file mutants are still killed. One M11 recorded as equivalent,
the final lineage's ranks allowed as the anchor, is now killed: the new test reads
`secondary_fill`'s anchor, which that mutant sets to the family where it should be NULL.

###### Tests

**369 pass on all tiers, in 39 s in parallel** (368 at the refactor). The unit tier
has 348 passed and 21 skipped, in 7.8 s in parallel.

##### M11 addendum review

`/code-review medium` on `259ae99..5028ecf` (the addendum's plan, red, green and
refactor; 2026-11-17): 8 findings, each checked against the code and the reference
build.

**Fixed,** with review red and green commits:
- ***S* is excluded from the secondary file's comparison only** (the user,
  2026-11-17). The addendum changes only secondary lines, and AB936074's primary line
  is byte-identical to ref1's, so excluding it there only lost coverage. The primary
  values return to M11's: 2,800 / 3,625 excluded, 26,000 kept. `_compare` takes the
  ids to exclude from one file only.
- **One definition of a genus GTDB has only in pieces.** `secondary_fill` gains
  `in_pieces`: whether the line's genus is filled from LTP and GTDB has it only in
  suffixed pieces. It is computed once per record; the pieces are looked up straight
  from the filled lines, without a second join; and the log counts the column. Before,
  the log restated the fill's condition in its own query, and the lookup ran a
  subquery the join made redundant.
- **A test for a mutant that survived the fix:** where the tree places a record in a
  piece (gK_A), its line neither takes a piece nor keeps a plain name. Without the
  final lineage's genus in `in_pieces`, the reference build would log 17 pieces taken
  instead of 1: 16 lines are placed so, AY995150 in *Spirochaeta_B* for example.
- **A pitfall, noted in `_only_in_pieces`:** its argument must name its table, since
  an unqualified `lin` inside the helper's subqueries is `gtdb_labels`' own. Green's
  first try of the fix fell into it, and the tests caught it.

Both files of the reference build are identical to green's.

**Dismissed:**
- **The species could identify the piece.** The exact pass already matches a species
  GTDB has under a piece of its genus, since it compares base names (LTP's "gK sN"
  matches GTDB's "gK_B sN"), so such a record is complete in the primary file and has
  no secondary line. None of the 18 lines has such a species.
- **A piece is taken on weak evidence** when GTDB has one piece and the final lineage
  is short. That is the rule decided: the one piece the lineage allows. AB936074 is
  such a case, and its LTP family, Sphingomonadaceae, is the piece's. No written
  secondary line's final lineage stops above phylum.
- **Only genus is covered.** The scope decided: no rank above genus has a filled label
  GTDB has only in pieces on the reference inputs, and a suffixed species is never an
  LTP record's, as the addendum's plan says.
- **The log's cost:** the finding assumed about 150,000 rows. `secondary_fill` has
  2,737, and the query took 0.014 s; the fix above makes it a plain count anyway.

### M13: Corrections and normalization

*Status: done (2026-11-18); reviewed and approved. Plan: required; approved
2026-11-18, and its expected values, set *C* and rule (b) the same day. The plan is
below (the audit of every correction, the rules, and the result measured with a
prototype), followed by the result and the review.*

- **Goal:** fix the four defects in how LTP's input is cleaned. D6: pltax's KF303137
  replacement deletes the species. D7: pltax's per-record corrections were never
  applied, so LTP's typos remain. D8: non-breaking spaces in LTP's names; a mis-decoded
  one inside a name nulls the species. D14: the reference taxdump calls the domain rank
  `superkingdom`, so no record ever matches a domain through a synonym.
- **Decided (2026-11-17 and 2026-11-18),** after the user asked on 2026-11-13 that
  every correction be checked before any is applied:
  1. **Records that only add an NCBI taxid are removed:** 56 GTDB and 49 LTP records
     whose original and corrected names are equal. pltax's comment says the files were
     to "retain ncbi tax id", and miintax reads no per-record NCBI taxid (D13).
  2. **The GTDB corrections file is retired.** miintax takes GTDB's names as GTDB
     publishes them, and has no GTDB correction code.
  3. **Two kinds of LTP species correction are applied:**
     - a ***spelling*** fix keeps the genus, and fixes an epithet LTP truncates or
       misspells, or LTP's formatting. Evidence: the corrected name is NCBI's
       scientific name for the record's taxid, **or** a species in the loaded GTDB;
     - a ***renaming*** gives the species another name, usually another genus.
       Evidence: NCBI's scientific name **and** a GTDB species.
  4. **A record whose evidence fails is removed from the file,** with its reason
     below.
  5. **Evidence is checked again at every build,** against the taxdump and the GTDB
     loaded: "we cannot overfit to specific versions of LTP and GTDB as those systems
     make new releases". A correction whose evidence fails is skipped with a warning
     naming it.
  6. **A correction states the value it expects.** If the record already has the
     corrected value, the correction is logged and skipped. If it has any other value,
     **the build fails**, naming the records. If the accession isn't in the LTP input,
     the correction doesn't apply, and is counted in the log.
  7. **pltax's lineage fixes move into the data file:** AJ288899 (its phylum repeated)
     and HQ223108 (an empty rank). **KF303137's replacement is dropped** (D6): LTP
     10_2024's lineage has the genus.
  8. **LTP's whitespace is normalized:** `Â` followed by a non-breaking space (UTF-8's
     bytes for it, read as cp1252), and any other non-breaking space, becomes a space;
     then the species and each rank of the lineage are trimmed. This fixes D8, and
     replaces pltax's removal of the first ` Bacteria`.
  9. **NCBI's `superkingdom` rank reads as `domain`** (D14).
  10. **`miintax/data/*.ndjson` is declared as package data.**

#### M13 plan

##### The audit: every correction record

Checked against LTP 10_2024 (with its whitespace normalized), the reference taxdump
and GTDB r232. "NCBI" means the corrected name is the scientific name of the record's
taxid; "GTDB" means r232 has a species with the corrected name's genus and epithet,
ignoring GTDB's suffixes.

**The GTDB file (58 records) is retired.**
- 56 only add a taxid. 54 of the 58 ids are not GTDB r232 genomes; 36 are tree tips.
- Its two renamings:
  - G900660435, *Mycoplasma orale* to *Metamycoplasma orale*: r232 already has
    *Metamycoplasma orale* for it;
  - G000420225, *Mycoplasma moatsii* to *Mesomycoplasma moatsii*: not in r232.

**The LTP file (108 records): 26 are kept and 82 removed.** 59 change a name: 21 keep
the genus and 38 change it. The new file also holds pltax's 2 lineage fixes, which
were in its code: 28 records in all.

*Kept: 14 spelling fixes.* Each was in LTP 10_2024 with the original name.

| Accession | LTP 10_2024 | Corrected | What LTP gets wrong | Evidence |
|---|---|---|---|---|
| KJ606916 | *Yersinia rochesterensi* | *Yersinia rochesterensis* | truncated epithet | NCBI, GTDB |
| MW540506 | *Bifidobacterium choladohabitan* | *B. choladohabitans* | truncated epithet | NCBI |
| MN955413 | *Chryseobacterium caseinilyticu* | *C. caseinilyticum* | truncated epithet | NCBI, GTDB |
| MT180568 | *Halomonas bachuensi* | *H. bachuensis* | truncated epithet | GTDB (NCBI: *Billgrantia bachuensis*) |
| DQ296030 | *Humidesulfovibrio arcti* | *H. arcticus* | truncated epithet | NCBI |
| MK085088 | *Nocardioides lijunqinia* | *N. lijunqiniae* | truncated epithet | NCBI, GTDB |
| MG768961 | *Pedobacter pollutisol* | *P. pollutisoli* | truncated epithet | NCBI |
| LR797591 | *Pseudomonas neuropathic* | *P. neuropathica* | truncated epithet | NCBI |
| KY310591 | *Altericroceibacterium endophyticus* | *A. endophyticum* | epithet's gender | NCBI, GTDB |
| HQ433466 | *Litchfieldia salsus* | *L. salsa* | epithet's gender | NCBI, GTDB |
| KX865139 | *Niallia endozanthoxylicus* | *N. endozanthoxylica* | epithet's gender | NCBI |
| DQ504377 | *Salibacterium aidingensis* | *S. aidingense* | epithet's gender | NCBI, GTDB |
| AB009936 | *Staphylococcus urealyticus* | *S. ureilyticus* | the corrected spelling | NCBI, GTDB |
| ADMV01000001 | *Streptococcus oralis oralis subsp. oralis* | *S. oralis subsp. oralis* | the epithet repeated | NCBI |

*Kept: 12 renamings,* each confirmed by both NCBI and GTDB, and each in LTP 10_2024
with the original name and the original genus in its lineage.

| Accession | LTP 10_2024 | Corrected |
|---|---|---|
| L14624 | *Arcobacter cryaerophilus* | *Aliarcobacter cryaerophilus* |
| HE582779, D67023, D67022 | *Borrelia spielmanii*, *B. tanukii*, *B. turdi* | *Borreliella* |
| AB682225, EU516352, GQ259742 | *Chryseobacterium palustre*, *C. solincola*, *C. yonginense* | *Kaistella palustris*, *K. solincola*, *K. yonginensis* |
| FJ713810 | *Chryseobacterium buanense* | *Soonwooa buanensis* |
| FN178463 | *Olsenella umbonata* | *Parafannyhessea umbonata* |
| AM747813 | *Brevibacterium frigoritolerans* | *Peribacillus frigoritolerans* |
| GQ339899 | *Pseudoflavitalea ginsenosidimutans* | *Pseudobacter ginsenosidimutans* |
| CP000267 | *Albidiferax ferrireducens* | *Rhodoferax ferrireducens* |

*Added: pltax's 2 lineage fixes,* from its code (`LTP_LINEAGE_FIXES` in
`miintax/sources.py`), which LTP 10_2024 still needs:
- AJ288899 (*Bacteriovorax stolpii*): `Bacteria;Bdellovibrionota;Bdellovibrionota;…`
  repeats the phylum, shifting every rank below it;
- HQ223108 (*Thermoleophilum minutum*): `Bacteria;Actinomycetota;;Thermoleophilia;…`
  has an empty rank after the phylum.

*Removed: 49 that only add a taxid* (decision 1): AAGX01000019, AB021404, AB244764,
AB245347, AB278570, AB680686, AF125878, AF418179, AM849034, AUAL01000024, AY457067,
AY457084, CP001087, CP002881, CP012573, DQ991964, EU560726, EU580141, FJ655918,
GU434243, HE614873, HE860713, JN175340, JN399173, KF265350, KJ632518, KR698371,
KT962840, KU201962, KX129901, KX987135, M23933, M23940, MF983698, MG200147, MG780325,
MH043116, MK007076, MK300544, MN381950, MN620389, MN620391, MN911321, MT556637,
MW811459, MZ041112, U09761, U30254, X75620. LTP 10_2024 has another name for 6 of
them: 5 *Mycoplasmoides* species it files as *Mycoplasma*, and EU580141 *Treponema
caldarium*, now *Gracilinema caldarium*.

*Removed: 24 renamings without evidence* (decision 4):
- **14 to *Alkalihalobacillus*:** AB043858 *akibai*, AJ606037 *alkalisediminis*,
  CP019985 *clausii*, X76446 *gibsonii*, HM054473 *hunanensis*, LN610501
  *kiskunsagensis*, AB086897 *krulwichiae*, GQ292773 *nanhaiisediminis*, KR611043
  *oceani*, AY258614 *patagoniensis*, HQ620634 *shacheensis*, KY612314
  *urbisdiaboli*, AB043851 *wakoensis*, HM054474 *xiaoxiensis*. For 13 of them LTP,
  NCBI and GTDB r232 all use the original name, in *Halalkalibacter* or *Shouchella*,
  and neither NCBI nor GTDB has the species in *Alkalihalobacillus*. X76446 is also
  stale: LTP 10_2024 and NCBI have *Alkalicoccobacillus gibsonii*.
- **8 confirmed by one source or none:**
  - EF440185 *Rhizobium selenitireducens* to *Allorhizobium*: GTDB only (NCBI:
    *Ciceribacter selenitireducens*);
  - AB021189 *Lederbergia lentus* to *Bacillus lentus*: neither (NCBI: *Lederbergia
    lenta*);
  - U96917 *Geomonas bremense* to *Citrifermentans bremense*: NCBI only; GTDB has no
    *Citrifermentans*;
  - LC329340 *Spongiibacterium fuscum* to *Coraliitalea coralii*: NCBI only; GTDB has
    the original;
  - MH454613 *Bacillus salinus* to *HMF5848 sp003944835*: GTDB only. The corrected name
    is a GTDB placeholder, and NCBI's name for the taxid is *Bacillus sp. (in:
    firmicutes)*;
  - LN810645 *Cereibacter alkalitolerans* to *Luteovulum alkalitolerans*: neither; NCBI
    and GTDB use the original;
  - AB012590 *Zimmermannella alba* to *Pseudoclavibacter alba*: NCBI only;
  - FR733664 *Treponema stenostreptum* to *Spirochaeta stenostrepta*: neither (NCBI:
    *Zuelzera stenostrepta*).
- **2 that give another epithet in the same genus,** so they are renamings, not
  spelling fixes: MH355952 *Komagataeibacter pomaceti* to *K. cocois*: neither (NCBI:
  *Novacetimonas cocois*); KY019172 *Staphylococcus ursi* to *Staphylococcus
  sp010365305*: GTDB only (a placeholder; NCBI's name for the taxid is *Staphylococcus
  sp. MI 10-1553*).

*Removed: 3 spelling fixes without evidence:* JAHSTU000000000 *Pseudomonas
azerbaijanoccidentalis* to *azerbaijanoccidens*, CP077078 *P. azerbaijanorientalis* to
*azerbaijanoriens*, and CP077075 *P. xanthosomatis* to *xanthosomae*. NCBI and GTDB
both use LTP's spelling.

*Removed: 2 stale spelling fixes,* which would fail the build: AF412976 expects
*Mycoplasmopsis cricetul* and FJ226577 *Mycoplasmopsis gallopavoni*. LTP 10_2024 has
*Mycoplasma cricetuli* and *Mycoplasma gallopavonis*: the epithets are fixed, and LTP
files them under *Mycoplasma*.

*Removed: 3 not in LTP 10_2024:* X94967, ABOU02000049 and AAVP02000040, the
*Ruminococcus* species *gnavus*, *lactaris* and *torques*, to *Mediterraneibacter*.

*Removed: 1 already corrected:* AB021399 *Pseudomonas cissicola* to *Xanthomonas
cissicola*, which LTP 10_2024 has.

##### The rules

**The data file,** `miintax/data/ltp-corrections.ndjson`: one JSON object per line, with
exactly these keys.
- `accession`: LTP's accession.
- `kind`: `spelling`, `renaming` or `lineage`. A spelling and a renaming correct the
  species name; a lineage fix corrects the lineage.
- `original`: the value expected in the input, after normalization: the species name,
  or the lineage without the species.
- `corrected`: the value set.
- `ncbi_taxid`: the taxid whose scientific name confirms the corrected name; `null` for
  a lineage fix.
- `evidence`: why the record was added, and what confirmed it then. For example,
  "LTP truncates the epithet; the corrected name is NCBI's scientific name for the
  taxid, and a GTDB r232 species".

A spelling fix keeps the genus, and an accession has at most one record. A file that
breaks any of this fails the build, naming the line.

**Normalization,** in `load_ltp`: decision 8. `ltp_raw` keeps the file as read, and
`ltp_lineage` is built from the normalized values.

**The outcome of each record,** in this order:
1. **not in input:** LTP has no record with the accession;
2. **already corrected:** the record has the corrected value. For a renaming, its
   lineage's genus must also be the corrected name's genus;
3. **stale:** the record has any other value than `original`. For a renaming, its
   lineage's genus must also be the original name's genus. The build fails, naming
   every stale record with the value found and the value expected;
4. **no evidence:** the evidence doesn't hold in the loaded taxdump and GTDB. A
   warning names the record and which source didn't confirm it, and the record is left
   as it is;
5. **applied.**

**The evidence,** checked at every build:
- *NCBI confirms* when `corrected` is the scientific name of taxid `ncbi_taxid`;
- *GTDB confirms* when GTDB has a species whose genus and epithet, without GTDB's
  suffixes, are the corrected name's first two words;
- a spelling fix needs NCBI or GTDB; a renaming needs both;
- a lineage fix needs no external data: `corrected` must be `original` without its
  empty ranks, and without a rank that repeats the one before it.

**Applying:** a spelling fix sets the species. A lineage fix sets the lineage. A
renaming sets the species, and the lineage's genus (its sixth rank) to the corrected
name's genus. *Decided (2026-11-18): rule (b)* for the ranks above that genus, which
agrees with NCBI's record for AM747813. All 12 renamings but one stay in
their family. AM747813, *Brevibacterium frigoritolerans*, moves from Actinomycetota to
Bacillota, and LTP 10_2024 files its 18 other *Peribacillus* records under
`Bacteria;Bacillota;Bacilli;Caryophanales;Bacillaceae`. Two rules:
- **(a) the genus only,** as the approved plan says. AM747813's lineage becomes
  `…;Actinomycetota;Actinomycetes;Micrococcales;Brevibacteriaceae;Peribacillus`, which
  contradicts LTP's own *Peribacillus*;
- **(b) LTP's placement of the corrected genus:** the ranks above the genus are those
  of LTP's records of that genus, when they all agree, and the record's own otherwise.
  AM747813's lineage becomes `…;Bacillota;Bacilli;Caryophanales;Bacillaceae;
  Peribacillus`. For the other 11 it is the same as (a).

On the reference inputs both rules give byte-identical files: AM747813 takes its type
strain at species, which doesn't read LTP's ranks above. They differ only in
`ltp_lineage`. The prototype uses (b).

**Where it runs:** `correct_ltp(con, path)`, in a new `miintax/corrections.py`, after
`load_ncbi`, since the evidence needs NCBI's names and GTDB. It creates
`ltp_corrections(accession, kind, original, corrected, found, ncbi, gtdb, outcome)`:
one row per record, with the value found in the input and whether each source confirms
(NULL for a lineage fix). It then rebuilds `ltp_lineage` for the applied records. It
logs the count of each outcome.
- `build(…, ltp_corrections=…)` defaults to the packaged file, found through
  `importlib.resources`. `miintax build --ltp-corrections PATH` gives another; an empty
  file applies none.
- `load_ltp` no longer applies `LTP_LINEAGE_FIXES` or `LTP_LINEAGE_REPLACEMENTS`;
  both go.
- `ncbi_names_query`: `CASE t.rank WHEN 'superkingdom' THEN 'domain' ELSE t.rank END`.
  Taxdumps from 2025 on call that rank `domain`.
- `pyproject.toml`: `[tool.setuptools.package-data] miintax = ["data/*.ndjson"]`.

**Refinements to the approved plan,** found in step 0:
- The data file has no `field` key: the kind says which field a correction sets.
- `ltp_raw` keeps the file as read, as its test says, rather than the normalized
  values; normalization happens where `ltp_lineage` is built.
- A record giving another epithet in the same genus is a renaming, needing both
  sources. A spelling fix must keep the genus, which the build checks.
- An accession has at most one record.
- A renaming's ranks above the genus: (a) or (b) above.

##### The expected result, measured with a prototype

The prototype applies these rules by replacing miintax's functions (in the scratch
directory) and builds the reference inputs with the draft data file of 28 records.

- **All 28 corrections are applied;** no record is stale, without evidence, already
  corrected or missing. **I1–I4 all hold.**
- **`miintax diff` against M11:**
  ```
  primary: 28,800 lines -> 28,800 lines; 0 added, 0 removed, 17 changed
    changed by rank: phylum 1, genus 11, species 5
    changed LTP lines by method: exact -> type_strain 15, ncbi_synonym -> type_strain 1, phylogenetic -> type_strain 1
  secondary: 2,590 lines -> 2,574 lines; 1 added, 17 removed, 2 changed
    changed by rank: species 2
    changed LTP lines by method: exact -> exact 2
  ```
- **The 17 changed primary lines** are corrected records that now take their type
  strain at species. Their corrected name is NCBI's scientific name, which links them
  to their type genomes.
  - 7 spelling fixes, which stopped at genus: AB009936 *Staphylococcus ureilyticus*,
    DQ504377 *Salibacterium aidingense*, HQ433466 *Litchfieldia salsa*, KJ606916
    *Yersinia rochesterensis*, KY310591 *Altericroceibacterium endophyticum*; and two
    that GTDB files in another genus: LR797591 goes from g__Chryseomonas (a genus
    synonym match) to *Aquipseudomonas neuropathica*, and MW540506 from
    g__Bifidobacterium to *Bombiscardovia choladohabitans*.
  - 10 renamings: the three *Borreliella* records, from g__Borrelia; AB682225 and
    EU516352 (*Kaistella*), FJ713810 (*Soonwooa*), FN178463 (*Parafannyhessea*),
    GQ339899 (*Pseudobacter*) and L14624 (*Aliarcobacter*), from a family match with no
    genus; and AM747813, from p__Actinomycetota; …; g__Brevibacterium to
    p__Bacillota; c__Bacilli; o__Bacillales; f__DSM-1321; g__Peribacillus;
    s__Peribacillus frigoritolerans.
- **The secondary file:** the 17 lines of those records go, since their primary lines
  are complete. DQ296030 and KX865139, whose genus is anchored, keep LTP's species
  with its spelling fixed (*Humidesulfovibrio arcticus*, *Niallia endozanthoxylica*).
  KF303137's line is added (D6): LTP's species, *Aestuariibaculum scopimerae*, below
  the genus its primary line stops at.
- **Applied, with no line changing:** GQ259742 already took *Kaistella yonginensis*
  from its type strain, linked through NCBI's synonym *Chryseobacterium yonginense*;
  ADMV01000001 already took its type strain's *Streptococcus oralis*; pltax had applied
  AJ288899's and HQ223108's fixes; CP000267, MG768961, MK085088, MN955413 and MT180568
  are not tree tips.
- **Normalization and D6** change the parsed lineage of 3 records:
  - KF303137, a tree tip, keeps its species (its secondary line, above);
  - OP696622 (LTP's *Bifidobacterium longum subsp. Iuvenis*) and LC314802
    (*Alicyclobacillus hesperidum subsp. aegles*) keep theirs, which the mis-decoded
    space had nulled. Neither is a tree tip.

  65 more lineage strings only lose whitespace, and parse as before: 58 whose species
  ends in a non-breaking space, 6 whose species ends in a space, and MK554532, whose
  genus is `Caulifigura `. GQ259742's species also ends in a space; it is corrected.
- **D14** changes nothing on the reference inputs: the taxdump's 42 `superkingdom`
  names become `domain`, but LTP's domains are exactly GTDB's (Bacteria 19,605,
  Archaea 677, none 4), so no domain-rank synonym is ever needed.
- **The type-strain pass** links 17,120 records (was 17,097): 21 corrected records and
  the 2 subspecies. Used 16,985 (was 16,962); name_deeper 120 and contradicted 15 stay.
  Tree conflicts: genus 1,367 and species 8,304 (were 1,366 and 8,296). No other
  record's outcome or conflict changes.
- **The name-and-tree lineage** changes for 22 records: the corrected and
  normalized ones. One of them, CP000267 (*Rhodoferax*, split in GTDB), now gets its
  genus's consensus parent at family (extended: 178, was 177).
- **Cost:** three builds each, alternating: M11 11.5–11.8 s and 3.99–4.03 GB at peak;
  the prototype 12.0–12.1 s and 3.97–4.02 GB. The prototype parses LTP's lineages three
  times; the implementation parses them once, plus the corrected records.

##### Parity: the set *C*

A seventh set, *C*, holds the LTP ids whose parsed lineage (`ltp_lineage.lin`)
differs from pltax's (`components/ltp_lineage.parquet`): the records M13 corrects or
normalizes on purpose. *C* is excluded from both files' comparisons, and *P* and *T*
are computed outside *C*, so *P* stays the polyphyletic pass's differences and *T* the
type strain's.
- ***C*** = 29: the 26 species corrections, KF303137, OP696622 and LC314802.
  AJ288899 and HQ223108 are not in it: pltax made the same fixes.
- ***P*** = 666: 5 of M11's 671 move to *C* (AB682225, EU516352, FJ713810, FN178463,
  L14624), and none joins.
- ***T*** = 2,906: ADMV01000001 moves to *C*, and none joins.
- *A* (350), *Q* (151,024) and *S* (1) don't change; one id of *C* is also in *A*.
  *U* ⊆ *A* still holds.

| File | miintax | ref1 | Excluded ids, miintax / ref1 | Kept lines, byte-equal |
|---|---|---|---|---|
| primary | 28,800 | 29,625 | 2,815 / 3,640 | 25,985 |
| secondary | 2,574 | 4,897 | 329 / 2,652 | 2,245 |

##### Found, recorded for later

- **JAMKYL010000000** (*Oxalobacter paeniformigenes*): LTP's lineage is
  `Bacteria; Pseudomonadota; Betaproteobacteria; Burkholderiales;|Oxalobacteraceae;
  Oxalobacter.`. After trimming, `|Oxalobacteraceae` and `Oxalobacter.` still aren't
  labels, so its family and genus are NULL. It is not a tree tip, and no rule here
  fixes it.
- **AB021189:** LTP's *Lederbergia lentus* is NCBI's *Lederbergia lenta*, a spelling
  fix pltax's file doesn't have.
- **New corrections** beyond pltax's files are for later, with the same evidence rules.

##### Tests

- **New** (`tests/test_corrections.py` unless named):
  - each outcome: a spelling fix applied through NCBI alone and through GTDB alone; a
    renaming applied, moving the genus (and, under (b), taking LTP's placement); the
    two lineage fixes, moved from `test_sources`; already corrected, for a spelling
    and for a renaming, which needs the genus too; not in input; stale, raising and
    naming every stale record, including a renaming whose lineage has another genus;
    no evidence, for a spelling with neither source, a renaming with one, and a lineage
    fix that isn't structural, each warning and leaving the record;
  - GTDB's suffixes don't count against the evidence; the original matches after
    normalization (GQ259742's trailing space);
  - `ltp_corrections`' rows, and the log;
  - a malformed file raises, naming the line: an unknown kind, a missing or unknown
    key, a spelling fix that changes the genus, an accession twice; an empty file
    applies nothing;
  - the packaged file: every record is well formed and has evidence, and it ships as
    package data;
  - `test_sources`: normalization (an inner `Â` and non-breaking space become a space,
    a trailing one is trimmed, every rank is trimmed), with `ltp_raw` as read;
  - `test_output` or `test_pipeline`: `build` applies the packaged file by default,
    and another file when given; `test_cli`: `--ltp-corrections`.
- **Expected values that change** (permission asked with this plan):
  - **`test_sources`:**
    - `test_a_leading_space_before_bacteria_is_removed_once` becomes "every rank is
      trimmed": ` Bacteria;Bacillota; Bacteria` gives
      `Bacteria;Bacillota;Bacteria;Bacillus subtilis` (was `…; Bacteria;…`);
    - `test_aj288899_duplicated_phylum_is_collapsed` and
      `test_hq223108_empty_rank_is_removed` move to `test_corrections`, with the same
      expected strings; `load_ltp` alone now keeps LTP's lineage;
    - KF303137 keeps its species: `…;Aestuariibaculum;Aestuariibaculum suncheonense`
      and species `suncheonense` (was ending at `Aestuariibaculum`, species NULL); its
      D6 tag goes;
    - `test_load_ncbi_reads_every_name_with_its_rank`: taxid 2's rank is `domain` (was
      `superkingdom`).
  - **`test_exact`'s** `test_synonyms_use_the_rank_string_literally` keeps its values:
    the exact pass still compares rank names literally. Its D14 tag goes, and its
    docstring says `load_ncbi` reads `superkingdom` as `domain`.
  - **`test_lineage`'s** `test_inner_non_breaking_space_is_not_a_label` keeps its
    values, as the parser's behavior. Its D8 tag goes, and its docstring says LTP is
    normalized before it is parsed.
  - **`test_output`:** `STAGES` gains `ltp_corrections`.
  - **`test_parity_sources`'s** `test_ltp_lineage_matches_pltax` (csv and parquet):
    the structs equal pltax's except for 5 records M13 changes on purpose (AJ288899
    and HQ223108, which the corrections now fix; KF303137, OP696622, LC314802), and
    each string equals pltax's with its whitespace normalized; 66 differ from pltax's
    in whitespace only. (Was: all 20,286 equal.)
  - **`test_parity_build`:**
    - the set *C*; sizes (350, 666, 2,906, 151,024, 1, 29) for *A*, *P*, *T*, *Q*,
      *S*, *C* (was (350, 671, 2,907, 151,024, 1));
    - primary `(28,800, 29,625, 2,815, 3,640, 25,985, 0, 0, 0, True)` (was 2,800,
      3,625, 26,000 in the middle);
    - secondary `(2,574, 4,897, 329, 2,652, 2,245, 0, 0, 0, True)` (was 2,590, 332,
      2,639, 2,258); the docstring's 2,307 lines fewer than ref1's becomes 2,323;
    - type strains: used 16,985 (was 16,962); by method type_strain 16,985, exact
      2,470, ncbi_synonym 128, phylogenetic 633 (were 16,962, 2,491, 129, 634);
      consensus 66 and none 4 stay; tree conflicts genus 1,367 and species 8,304 (were
      1,366, 8,296); the docstring's 17,097 linked records become 17,120.
  - **Unchanged:** `test_parity_invariants`, `test_parity_phylo`, `test_parity_exact`,
    `test_parity_lineage`, `test_cli`, `test_diff`, `test_releases` and the tiny build.
    With the prototype installed, exactly the 9 tests above fail and the other 360
    pass.
- **Refactor:**
  - DESIGN.md: the result; the registry's D6, D7, D8 and D14 fixed; §4.4's
    `ltp_corrections`; §5.3's *C*; the layout of `miintax/data/`.
  - CLAUDE.md and README: the corrections are applied; `--ltp-corrections`.
  - Mutation checks: each outcome, each evidence rule, the renaming's genus, each
    normalization step, the `superkingdom` mapping and the log.
- **Exit:** the invariant report, and `miintax diff` against M11, with every changed
  line explained, as above.

##### Process

Red, green and refactor, one commit each, stopping after each; `/code-review medium`;
the user's review; the squash into `M13: Corrections and normalization`, keeping this
plan's commit separate; `main` fast-forwarded; then ask about pushing. Green rewrites
`miintax/data/ltp-corrections.ndjson` to the 28 records above and removes
`miintax/data/gtdb-corrections.ndjson` (approved, decision 2).

#### M13 result

Implemented as the plan says: red `5cba10a`, green `5dca38e`, then refactor.

- **The reference build** exits 0, and its files are byte-identical to the prototype's,
  so every number in the plan holds: I1–I4 hold, and `miintax diff` against M11 is as
  above. It logs:
  ```
  ltp_corrections: applied: 28
  ltp_corrections: already corrected: 0
  ltp_corrections: not in input: 0
  ltp_corrections: no evidence: 0
  ```
- **Cost:** three builds each, alternating: M11 11.7–11.9 s and 3.95–4.03 GB at peak;
  M13 11.9–12.3 s and 4.07–4.18 GB. The three M13 builds give identical files.
- **Package data:** a wheel built from the repository holds
  `miintax/data/ltp-corrections.ndjson`.

##### Deviations from the plan

- **A missing corrections file.** DuckDB's `read_text` gives no row for a file that
  doesn't exist, rather than an error, so a mistyped path would have corrected nothing,
  silently. `correct_ltp` requires the path to name exactly one file, and
  `miintax build` checks it before anything is created (exit 2). A red test found this.
- **KF303137's test** reads LTP 10_2024's lineage, which has the genus. The old test's
  lineage, from an earlier LTP release, lacks it, so the species would take the genus's
  place. The expected values are the approved ones.
- **Temporary tables.** The file's lines and records are read into temporary tables,
  dropped once `ltp_corrections` is built; the corrected records are parsed into one
  that is dropped once `ltp_lineage` is updated.
- **`lineage.trim`** is public, since `sources.py` uses it.

##### Mutation checks

Each mutant was applied to the source and the unit tier run; all 44 are killed.

| Area | Mutants | Killed by |
|---|---|---|
| Outcomes | not in input never; already corrected never; already corrected, or stale, ignoring a renaming's genus; stale not raised | the outcome tests, the renaming's genus test, the stale tests and the CLI's stale test |
| Evidence | a spelling needing both sources; a renaming needing one; NCBI ignoring the taxid, or taking any name class; GTDB comparing suffixes; a lineage fix unchecked; the cleaning keeping repeated or empty ranks; no warning | the applied and no-evidence tests, the taxid tests, `ltp_corrections`' rows and the lineage-fix tests |
| Applying | nothing applied; every outcome applied; a renaming keeping its genus; LTP's placement ignored (rule a); a placement despite disagreement; a lineage fix setting the species | the applied tests, the two placement tests and the lineage-fix tests |
| The file | two corrections of a record; a missing file; unknown or missing keys; empty text; an unknown kind; a lineage fix with a taxid; a species fix without one; one-word names; a spelling changing the genus; a correction of nothing; zero counts not logged | one malformed-file case each, the duplicate test, the missing-file test and the log test |
| Normalization and NCBI | non-breaking spaces kept; a mis-decoded space keeping its `Â`; any `Â` replaced; nothing trimmed; lineage ranks not normalized; the species not normalized; `superkingdom` not read as `domain` | the whitespace cases, the trimming test, the subspecies test and `load_ncbi`'s test |
| Build and command line | the build skipping corrections, or ignoring the given file; `--ltp-corrections` ignored, or not checked | the build and CLI corrections tests |

##### Tests

416 pass on all tiers, in 48 s; the unit tier, 394 passed and 22 skipped, takes 8.1 s
in parallel.

#### M13 review

`/code-review medium` on `be82ae7..a7f376d` reported 10 findings. Four were fixed:
review red `d29f15d` added a test for each, which failed, and review green fixed them.
420 tests pass on all tiers, and the reference build's files don't change.

**Fixed:**
- **A taxid out of range.** `ncbi_taxid` accepted any JSON integer: a negative one
  became "no evidence", and one past BIGINT's range failed with a bare conversion error
  naming no line. A taxid must now be a positive integer that fits a BIGINT, or the
  line is named as malformed.
- **Blank lines.** A blank line holding a carriage return (a file with Windows line
  endings), a tab or a non-breaking space was reported as "not JSON". Lines are now
  trimmed of all Unicode whitespace, as LTP's names are.
- **A refused file left a working table.** A file refused for two corrections of one
  record left its temporary records table behind, so a second `correct_ltp` on the
  same connection failed on the table instead. It is now dropped on every path.
- **Milestone markers** in two parity tests' comments and docstrings ("the records M13
  changes") now say what changes.

**Dismissed:**
- **A renaming whose corrected genus LTP doesn't place keeps its own ranks above it,
  silently.** That is rule (b) as decided (2026-11-18): LTP's placement when its
  records of the genus agree, the record's own otherwise. 6 of the 12 applied renamings
  keep their own ranks, into 4 genera LTP has no record of (*Aliarcobacter*, the 3
  *Borreliella*, *Parafannyhessea*, *Pseudobacter*), each staying in its family; the
  other 6 take LTP's placement. `ltp_lineage` shows the result.
- **A renaming LTP has half made** (the species renamed, its lineage's genus not)
  fails the build as stale. That is decision 6: a record holding neither the original
  nor the corrected value needs a person's look, and the message names the species and
  the genus found and expected.
- **Runs of whitespace aren't collapsed,** so a non-breaking space beside a space
  would leave two. The decided rule is to replace and trim, and LTP 10_2024 has no
  name with two spaces after normalization.
- **The normalized records are computed four times.** `correct_ltp` takes 0.12 s in
  all on the reference inputs.
- **`_cleaned` repeats its split inside the second lambda.** A lineage has at most a
  few ranks, and only lineage fixes (2) use it.
- **A renaming within one genus could change the ranks above it.** It can't: the
  record is itself one of LTP's records of that genus, so either they all agree, and
  the placement is the record's own, or they don't, and the record keeps its own.

**Recorded for later:** LTP 10_2024 has three more irregular lineages, none of them
changed here. KY060010 (*Ulvibacterium marinum*) and OP600170 (*Candidatus
Kirkpatrickella diaphorinae*) stop at the family, so the appended species takes the
genus's place and fails to parse, as KF303137's did in an earlier release. MN080329
(*Marnyiella aurantia*) is `Bacteria/Bacteroidota/Flavobacteriales/Weeksellaceae~/g__MFBS3-17`.
One of the three is a tree tip. A lineage fix can only remove ranks, so fixing these
needs another kind of correction.

### M14: Move reusable pieces into duckdb-miint

*Status: done (2026-12-02); reviewed and approved. Plan: required, in two parts;
Part 1's approved 2026-11-19, Part 2's 2026-12-01, with the four expected values that
gain I6. Coordinated with the tax2tree work. Each part's plan is below, followed by its
result; then the review, whose fixes changed one more expected value with the user's
permission.*

**Exit met:** on when, every tier passes, and the reference build's files are
byte-identical to M13's (Part 2 result). Review green changes no output on the
reference inputs.

**Messages with miint:**
- `REQUEST-taxonomy-check` (localdocs `eabaa43`), answered on 2026-11-20 with
  `taxonomy_violations` in v1.2.0;
- `REQUEST-unicode-whitespace-in-names` (localdocs `e70d9e4`, 2026-12-01), open.

- **Scope:** lineage parse and format, base/suffix splitting, polyphyly, the nearest
  labeled tip, and the invariant checks become miint functions (C++ or SQL macros), done
  in the miint repository under its own review loop. miintax then switches to them.
  Whether the internal base-plus-suffix struct stays is decided here (Q9).
- **Exit:** miintax's output is identical to M13's.

#### M14 plan

##### What miint has (2026-11-18)

miint's release v1.1.0 (`f2a1243b`, 2026-11-16) has most of the candidates, from the
feature request answered on 2026-11-10:

| Candidate | In miint | M14 |
|---|---|---|
| lineage parse | `parse_lineage` (#415) | GTDB is parsed with it; LTP's lineages have no rank prefixes, so miintax keeps its own positional parser for them |
| base/suffix split | `gtdb_label`, `gtdb_species_label` (#428) | used wherever a base name or suffix is needed |
| `superkingdom` read as `domain` | `lineage_rank` (#428) | `coalesce(lineage_rank(rank), rank)` replaces M13's CASE |
| polyphyly detection | a documented recipe, not a function | written as that recipe, on `gtdb_label` |
| nearest labeled tip | `tree_nearest_tip`, `tree_ancestors` | used since M5b |
| lineage format | none | stays in miintax: the GG2 string (seven ranks, `'; '`, empty tags, the species written with the lineage's genus) is GG2's own |
| I1, I2, I4 | none; they are tax2tree's input validation, whose SQL surface miint began designing on 2026-11-18 | requested from miint; Part 2 |
| I3 (every id is a tree tip) | tax2tree reports unmatched ids as a diagnostic, not an error | stays in miintax |

##### Decisions (the user, 2026-11-18)

1. **Q9: miint's shared lineage schema.** `lin` becomes `STRUCT(domain, phylum,
   class, "order", family, genus, species, strain)`, all VARCHAR, the type
   `parse_lineage` returns, holding each name whole: `Bacillota_A`, and at species the
   binomial `Pseudomonas_E fluorescens_B`. `strain` is always NULL. pltax's struct,
   with its `<rank>_poly` fields and its epithet-only species, goes.
2. **GTDB is parsed with `parse_lineage`.** A malformed GTDB lineage fails the build,
   naming it, where pltax's parser left its ranks empty.
3. **NCBI ranks:** `coalesce(lineage_rank(rank), rank)`. The lineage ranks come from
   miint; a rank outside them (`no rank`, `clade`) stays as NCBI writes it.
4. **The invariants move to miint.** A localdocs REQUEST asks the miint project for a
   taxonomy check (gaps, a label under two parents, duplicate ids), designed into
   tax2tree's SQL surface. I1, I2 and I4 move to it in Part 2; M14 waits for it.
5. **Two parts, one milestone.** Part 1: the shared schema, `lineage_rank`, the miint
   pin, the REQUEST. Part 2, when miint ships the check: I1, I2 and I4 on it. Each part
   has its red, green and refactor; review and the squash come after Part 2, so `main`
   stays at M13 meanwhile.
6. **Q14: a minimum miint release.** `connect()` refuses a miint older than v1.1.0, and
   a build records the miint it used. The user chose DuckDB's community repository,
   which is signed; then found (below) that it serves a stale build, the user chose
   (2026-11-18): **microbio.me's tagged release builds for now**
   (`https://ftp.microbio.me/pub/miint/tagged`, unsigned), and the community
   repository once it serves v1.1.0 or later.
7. **miintax keeps miint in its own extension directory**, so another project
   installing miint from another repository doesn't force a reinstall (below).
8. **localdocs:** miintax gets a localdocs folder, for messages with other projects.

##### Measured (read-only, on M13's reference build)

- **The split.** `gtdb_label` and `gtdb_species_label` agree with miintax's base and
  suffix at every rank, NULLs included, for all 901,341 GTDB and 20,286 LTP records.
- **Parsing.** `parse_lineage` reads every GTDB lineage (and all 1,052,365 of pltax's
  reference, qc_failed included), and no LTP lineage: LTP's have no rank prefixes. At
  load, 20,278 LTP lineages have 7 fields, 2 have 6, 1 has 2, 2 have 8 (AJ288899 and
  HQ223108, before their corrections; `parse_lineage` would read an 8th field as the
  strain) and 3 are NULL.
- **Names that aren't GTDB labels.** 249 LTP names fail miint's label rules: 1 domain,
  1 phylum, 7 classes, 59 orders, 176 families (mostly `X_incertae_sedis`) and 5
  genera (`Aquipluma.`, `Candidatus Kirkpatrickella diaphorinae`, …). pltax's parser
  left those ranks empty; so does M14, by keeping a name only if miint's split reads it.
  Every GTDB name fits.
- **The genus of a species.** In 56 LTP records the genus written in the species
  differs from the lineage's genus (AF159453: genus `Rhizobium`, species
  *Pseudorhizobium banfieldiae*). M13 writes, matches and keys the species with the
  lineage's genus; taking the species' own would change 59 keys.
- **miint's releases.**
  - **The community repository serves a stale miint.** For DuckDB 2.0.0 on osx_arm64
    it serves commit `5fbea2ab` (2026-10-20), which reports a commit hash and lacks 7
    of the functions miintax calls (`parse_lineage`, `gtdb_label`,
    `gtdb_species_label`, `lineage_rank`, `read_gtdb_metadata`, `tree_ancestors`,
    `tree_nearest_tip`), although community-extensions' descriptor names v1.1.0
    (checked 2026-11-18).
  - microbio.me's tagged build (`/pub/miint/tagged/v2.0.0/`) reports v1.1.0 and has
    every function. Its branch-head build (`/pub/miint/v2.0.0/`, what miintax installs
    today) is rebuilt at every merge and reports a commit hash.
  - **Repositories conflict.** `INSTALL miint FROM` one repository fails, in either
    direction, when DuckDB's extension directory holds miint from another ("The
    extension is already installed but the origin is different"). micov installs
    miint from microbio.me's branch head into the shared `~/.duckdb`, so with a shared
    directory each project's run would force a reinstall (about 71 MB).

##### The prototype

A copy of miintax changed as below (scratch), building the reference inputs:
- both files byte-identical to M13's (28,800 primary and 2,574 secondary lines);
- all 32 of the build's tables and views identical to M13's, each lineage compared in
  pltax's form;
- I1–I4 hold, and `miintax diff` reports both files identical;
- the whole suite, with the test helpers changed as below, passes with no expected
  value changed (`test_lineage.py` aside, which red rewrites);
- on miint v1.1.0 (microbio.me's tagged build) as on the published build `445de8fa0e`,
  M13's code and the prototype both write M13's files byte for byte;
- cost, three alternating builds each on v1.1.0 (on when, 2026-11-19): M13 11.9–12.6 s
  and 2.7–4.0 GB peak memory, the prototype 11.5–12.0 s and 3.6–3.9 GB. Parsing GTDB
  with `parse_lineage` takes 0.07 s, against 0.32 s.

##### Part 1: `miintax/lineage.py`

- **`LINEAGE_TYPE`** is the shared schema's type. Every struct miintax builds has all
  eight fields, `strain` NULL; a test pins the type to `parse_lineage`'s, since DuckDB
  pads a struct missing a field without complaint.
- **Parsing.** `parse_lineages` (LTP and the tests' fixtures) splits on `;`, trims
  Unicode whitespace, removes each rank's own tag and ignores fields after the
  species, as before. New `parse_gtdb_lineages` uses `parse_lineage`. Both keep a name
  only if miint's split reads it (`gtdb_label`, or `gtdb_species_label` at species),
  and build the struct field by field, so a NULL lineage gives a struct of NULLs.
- **Name helpers on miint:** `base(name, rank)` (at species the epithet),
  `suffix(name, rank)` (at species the epithet's) and `unsuffixed(name, rank)`.
- **Kept, on whole names:**
  - `format_gg2`: each rank is its tag and the whole name; the species is the
    lineage's genus, the first word of the epithet and the epithet's suffix (with no
    genus, `s__ epithet`, as before);
  - `bare_names`, the formatter's pieces, unchanged;
  - `taxon_value`: the base name; at species the genus's base name and the epithet's
    first word;
  - `build_polyphyly`: the base name; at species the genus's base name and the whole
    epithet, polyphyletic by the epithet's suffix alone;
  - `conflicts` compares whole names; `scrub_below` also clears `strain`.
- **Removed:** `POLY`, `FIELDS`, `base_label`, the struct-level `suffix`, the regex
  helpers, and `constants.LABEL_PATTERN` and `SPECIES_PATTERN`.

##### Part 1: other modules

| File | Change |
|---|---|
| `constants.py` | `STRAIN` and `LINEAGE_FIELDS`; the label patterns go |
| `sources.py` | GTDB through `parse_gtdb_lineages`, a parse error a `ValueError` naming GTDB; `ncbi_names` ranks through `lineage_rank` |
| `phylo.py` | the consensus's genus keys (`genus_consensus`, `consensus_cases`) by base name, `taxon_value(lin, 'genus')` |
| `output.py` | `_filled` fills a rank with LTP's name without its suffix (`unsuffixed`), as before; `_anchored` without `POLY`; GTDB's pieces of a genus found by base name |
| `db.py` | `MIINT_FUNCTIONS` adds `gtdb_label`, `gtdb_species_label`, `lineage_rank`, `parse_lineage`; the install below |
| `pipeline.py` | `build_info` |
| `exact.py`, `typestrain.py`, `corrections.py`, `invariants.py`, `diff.py`, `cli.py` | none |

**Installing miint** (`miintax/db.py`):
- the default repository is `https://ftp.microbio.me/pub/miint/tagged`, miint's
  release builds; `MIINT_REPOSITORY` still overrides it, `MIINT_EXTENSION` still loads
  a local build;
- `extension_directory` is miintax's own,
  `${XDG_CACHE_HOME:-~/.cache}/miintax/duckdb-extensions`, or
  `MIINT_EXTENSION_DIRECTORY`; it doesn't follow `MIINTAX_CACHE_DIR`, so tests that
  move the release cache don't download miint again;
- `MIINT_MINIMUM = "v1.1.0"`. After `INSTALL`, an installed miint older than the
  minimum is replaced once with `FORCE INSTALL` (a repository serves only its latest
  release, and `INSTALL` never upgrades). A repository's miint that is still older, or
  that reports a commit hash, raises `MiintUnavailable` naming both versions. A local
  build may report a hash. The comparison is a pure function: `vX.Y.Z`, a `-rc.N`
  before its release;
- `allow_unsigned_extensions` stays set: the tagged builds are unsigned. It goes with
  the move to the community repository.

**Recording:** `build()` creates `build_info(item, version)`: the miintax, DuckDB and
miint versions the build ran with.

##### Part 1: tests

**No expected value changes.** Helpers change form:
- `tests/reference.py`: `to_pltax(lin)` gives a lineage in pltax's form (base names,
  `<rank>_poly` suffixes, the epithet at species), for every comparison with pltax's
  structs; `pltax_struct` renames pltax's own fields to that form; `from_pltax` turns
  pltax's structs into whole names where they feed the passes. Compared in pltax's
  form, *C* stays 29 and `test_parity_sources`' CHANGED stays 5 (compared as whole
  names, *C* would be 88, since LTP's species keep the genus they are written with).
- `tests/pass_inputs.lin` writes whole names; `test_corrections.species_of` takes the
  epithet from `gtdb_species_label`.
- `test_sources` (3 tests) reads lineages through `to_pltax`, keeping their values
  (`Actinomycetia` with suffix `A`, …); 2 tests in `test_releases` and 1 in
  `test_sources` use `connect()`, since parsing LTP now needs miint.
- `test_lineage.py`: the parser's 23 label cases are kept, now exercising miint's
  rules, so a change to them shows; the struct tests compare through `to_pltax`. One
  input changes: the species-without-genus case becomes a binomial with no genus in the
  lineage; its expected `s__ bar` stays.

New tests (red): `LINEAGE_TYPE` is `parse_lineage`'s type, and every `lin` of a build
has it; names miint's split rejects are NULL; an 8th field is ignored; a NULL lineage
is a struct of NULLs; a species naming another genus is written and keyed with the
lineage's genus; `conflicts` compares suffixes; a malformed GTDB lineage raises,
naming it; `ncbi_names` keeps `no rank`; `MIINT_FUNCTIONS`; the default repository
and extension directory; the version comparison; `FORCE INSTALL` of an older miint;
`build_info`.

##### Part 1: process

Red, green, refactor, each its commit and stop. Green's build of the reference inputs
must be byte-identical to M13's and to the prototype's. Refactor: §4.1–4.4, CLAUDE.md,
README, and mutants (the name check, the lineage's genus at species, the base-name
genus keys, `unsuffixed`, the rank coalesce, the version check, `build_info`).

##### Part 2

After miint's REPLY names a release with the check: a plan (I1, I2 and I4 on it, with
`invariant_violations`, `miintax check`'s report and its exit codes unchanged; any
difference from I1–I4 listed for the user), then red, green and refactor, and
`MIINT_MINIMUM` raised to that release. I3 stays in miintax. Then the review of the
whole milestone and the squash into `M14: Move reusable pieces into duckdb-miint`.

##### miint's reply (2026-11-20)

miint's REPLY (`REPLY-taxonomy-check.md`, from duckdb-miint, in reply to the request
below; received by the user on 2026-11-23):
- **The function:** `taxonomy_violations(taxonomy)`, a table function over a table or
  view with `feature_id` (VARCHAR, BIGINT or UUID) and the eight rank columns, in any
  order; other columns are ignored. It returns
  `kind, feature_id, rank, name, parent, detail`, one row per problem, and never raises
  for one. Its reference is miint's `docs/insdc_ncbi.md:695` at `v1.2.0`, "Check a
  taxonomy"; its cases are `test/sql/taxonomy_violations.test`.

  | `kind` | One row per | Filled |
  |---|---|---|
  | `multiple_parents` | input row putting a name under one of its several parents | `rank`, `name`, `parent` (NULL for a NULL rank) |
  | `gap` | row with a NULL rank above a set one | `rank`: the first NULL rank |
  | `duplicate_id` | row whose `feature_id` is on more than one row | none |
  | `invalid_value` | value empty, with whitespace at either end, starting with a rank prefix, or holding `;` | `rank`, `name`, `detail` |
  | `invalid_id` | row whose `feature_id` is NULL or `''` | `detail` |

- **The same checks as tax2tree's input store** (`TaxonomyStore`'s
  `FindRowViolations` and `FindMultipleParents`), run here over the names as given, so
  a taxonomy with no violations is one tax2tree accepts.
- **The mapping it proposes:** I1 is `multiple_parents` over the union of the two
  files; I2 and I4 are `duplicate_id` and `gap` over each file.
- **Acceptance:** every criterion of the request is met, with the request's cases ported.
  On M8's build of the reference inputs (`646d5f8`, built on when on 2026-11-20) it finds
  the same 41 I1 labels as `invariant_violations`, with equal counts for all 85 (label,
  parent) pairs and nothing else, in 0.018–0.024 s over the 34,569 lines.
- **Where:** duckdb-miint PR #495, merged as `8f82f2e7`, tagged `v1.2.0`. On 2026-11-23,
  microbio.me's tagged builds served v1.2.0 with `taxonomy_violations` (checked on when,
  osx_arm64); the community repository still served `5fbea2ab`. community-extensions
  #3688 points `ref` at `8f82f2e7` and awaits DuckDB's review.

**Where it differs from I1–I4,** for Part 2's plan to settle with the user:
1. **I1 spans both files; tax2tree's check doesn't.** tax2tree checks parents within
   each input, and checks the secondary taxonomy as pins against the lineages it emits,
   so a label whose parent differs between the two files fails there as a pin after
   decoration, not as an input error. Keeping I1 over the union is stricter than
   tax2tree; the user decides whether it stays.
2. **A gap is one row per line,** where I4 counts an id once per file
   (`test_i4_counts_an_id_once_per_file`): group by file and id to keep I4's count.
3. **An empty string isn't a NULL rank:** `''` is an `invalid_value` and a parent of its
   own. miintax's lines read through `parse_lineage` give NULL for an empty tag
   (`f__`), as I1 expects.
4. **Values compare byte for byte,** whatever the column's collation.
5. **Two new kinds,** `invalid_value` and `invalid_id`, report values and ids tax2tree
   would refuse. Whether they become invariants of miintax's output, or are filtered
   out, is the user's call.

##### The request to miint

`localdocs/projects/duckdb-miint/REQUEST-taxonomy-check.md`, from miintax: a SQL check
of a taxonomy in the shared schema returning every violation as rows: a label (rank
and whole name) under more than one parent, the parent being the label at the rank
directly above; a gap, a NULL rank above a set one; a duplicate id. It must return
rather than raise, report every violation, give the ids behind each, apply no
bad-name truncation, allow the parent check over rows whose ids repeat (I1 spans both
files), and ship in a release. The evidence is `tests/test_invariants.py` and M8's
build of the reference inputs, which violates I1 at 41 labels.

#### M14 Part 1 result

Red `951418a`, green `ac314c4`, then refactor.

- **Green's reference build,** on when, is byte-identical to M13's, with every table
  equal.
- **The refactor changes no SQL a build runs.** It was checked by comparing the
  generated text with green's. Its reference build and the parity tier ran on when
  with Part 2's (Part 2 result).
- **miint:** on 2026-11-30 the tagged builds served v1.2.1, which teedee installed for
  linux_amd64 (117 MB).

##### Deviations

- **Run on teedee.** The refactor's unit tier and mutants ran on teedee, in a new
  `miintax` env (Python 3.12.16, duckdb 2.0.0).
- **A cold extension directory.** On teedee, the first parallel run, on a new extension
  directory, failed. The workers each installed encodings and httpfs at once, and all
  but one failed on the directory's lock. One of two later runs, on a new directory
  holding only miint, failed the same way. miintax's own extension directory made this
  reachable: the shared `~/.duckdb` already had both. The conftest's miint check, which
  runs in pytest-xdist's controller before any worker starts, now installs them. Four
  runs on new directories passed.
- **`lineage_struct`.** `lineage._struct` is public. `output.py`'s two hand-written
  struct literals now use it, so only one place knows that `strain` is NULL. The
  generated text is unchanged.

##### Mutation checks

Each mutant was applied to the source and the unit tier run. 29 of 31 are killed; the
other 2 change nothing LTP 10_2024 can show.

| Area | Mutants | Killed by |
|---|---|---|
| The name check | every name kept; a species checked with `gtdb_label` | the unreadable-name tests and every build test |
| The lineage's genus at species | the species written, matched, or keyed for polyphyly with the genus written in it | `test_format_gg2` and the secondary file's fill; `test_taxon_value`; **added:** `test_polyphyly_keys_a_species_with_its_lineages_genus` |
| The base-name genus keys | the consensus keyed, and a genus's pieces looked up or joined, by whole name | the consensus tests and the pieces tests |
| `unsuffixed` | the name unchanged; the suffix kept above species; the epithet's suffix kept; the filled ranks not unsuffixed | `test_the_secondary_fills_base_names_without_suffixes` |
| The rank coalesce | NCBI's rank as written; `lineage_rank` alone | `test_load_ncbi_reads_every_name_with_its_rank` |
| The version check | never reinstalled; a hash not reinstalled; a candidate after its release; numbers compared as text; a tag matched at its start only; a local build's hash refused; a repository's hash accepted; an older release accepted; a plain `INSTALL` for the replacement; `connect()` skipping the check; `MIINT_EXTENSION_DIRECTORY` ignored | the version tests in `test_db.py`; **added:** `test_an_older_installed_miint_is_replaced_from_the_same_repository` |
| `build_info` | not created; miint, DuckDB or miintax not recorded | `test_a_build_records_the_versions_it_ran_with` and the build test |

The existing FORCE INSTALL test passed with a plain `INSTALL`, since it checks only
miintax's own message; the added test checks the statements sent.

**Not killed (2):**
- `consensus_cases` joins LTP's genus by its whole name instead of its base name;
- `unsuffixed` at species drops the suffix of the genus written in the species.

Both differ only for an LTP name that carries a GTDB suffix. None of LTP 10_2024's
20,286 records has one at any rank (checked on teedee). The second never reaches the
files either: a GG2 line writes the species with its lineage's genus, so it shows only
in `secondary_fill.lin`. No test pins them, since a test would fix a behavior no input
exercises.

##### Tests

On teedee, 437 pass and the 22 parity tests skip, in 8.3 s in parallel.

#### M14 Part 2 plan

I1, I2 and I4 move onto miint's `taxonomy_violations` (v1.2.0), its `invalid_value`
becomes a new invariant, I6, and `miintax check` reads lines with `parse_lineage`.

##### Decisions (the user, 2026-12-01)

1. **I1 stays over both files.** This is stricter than tax2tree's input check, which
   looks at each file alone.
2. **`invalid_value` becomes I6, "every name is one tax2tree accepts."** A build with
   one writes no TSV, as for I1–I4; `miintax check` reports it. I5 is taken: two builds
   are identical.
3. **I2, I4 and I6 count each id once per file,** as I2 and I4 do today.
4. **A build checks its taxonomy tables,** the eight rank columns it would give miint's
   tax2tree (`tree_decorate`), so it reads no line. **`miintax check` reads lines with
   `parse_lineage`.** A line it can't read fails the check as a malformed line does,
   exit 2, naming every such id.
5. **A REQUEST to miint** asks for Unicode whitespace at a name's ends to count as ASCII
   whitespace does (`REQUEST-unicode-whitespace-in-names.md`, low priority). Part 2
   doesn't wait for it.

##### Measured (teedee, 2026-12-01, miint v1.2.1)

- **Releases.** microbio.me's tagged builds serve v1.2.1, which has
  `taxonomy_violations`; v1.2.0 is the first release with it.
- **Input.** `taxonomy_violations` reads a temporary view, takes a BIGINT `feature_id`,
  and ignores other columns (file, id, lineage). So one call over both files, keyed by
  row number, gives I1, I4 and I6 with each row's file and id.
- **`parse_lineage`:**
  - it refuses `s__ bar` ("whitespace after its rank prefix") and `s__g__x` ("a
    second rank prefix");
  - it ignores ASCII whitespace around a field, so `p__B ; c__C` gives phylum `B`;
  - it keeps a trailing non-breaking space;
  - `TRY(parse_lineage(x))` is NULL for a line it refuses.
- **Whitespace is ASCII only.** `taxonomy_violations` reports `B ` as an
  `invalid_value`, but not `B` followed by U+00A0 or U+2003. Each of those is a parent
  of its own (the REQUEST).
- **On real outputs** I4 holds on ref1 (M8 result) and on M11's and M13's reference
  builds. So none of their lines has `s__ epithet`, which miintax writes only for a
  species with no genus.

##### Changes

| File | Change |
|---|---|
| `invariants.py` | `check_invariants(con, taxa)`: `taxa` names a relation `(file, id, lineage, domain … strain)`. `check_lines` on `lines` and I3 are unchanged. One `taxonomy_violations` call, keyed by row number over `taxa`, gives I1 (`multiple_parents`), I4 (`gap`) and I6 (`invalid_value`). One call per file, keyed by id, gives I2 (`duplicate_id`). A kind it doesn't map (`invalid_id`, or one miint adds later) raises `ValueError` naming it. `DESCRIPTIONS` and the units gain I6. New `parse_lines(con, lines, target)` creates `target` from `lines` with `parse_lineage`; if `TRY` finds lines it can't read, it raises `ValueError` naming their ids, with `parse_lineage`'s error for the first |
| `output.py` | `build_outputs` creates the view `line_taxa` from the two taxonomy tables, then calls `check_invariants(con, "line_taxa")`. The `lines` view stays |
| `cli.py` | `check`: `read_outputs`, `parse_lines`, `load_tree`, then `check_invariants` |
| `db.py` | `MIINT_MINIMUM = "v1.2.0"`; `MIINT_FUNCTIONS` adds `taxonomy_violations` |
| Docs | DESIGN §4.1 (I1, I2 and I4 promoted), §4.2 (the minimum), §4.4 (`line_taxa`; `invariant_violations` with I6), §4.5 (I6), §4.9 and R4; CLAUDE.md; README (the invariants list, v1.2.0) |

Each invariant's rows in `invariant_violations` stay what they are today:
- **I1:** label is the tag and name, for example `g__gA`. detail is each parent with its
  tag, an empty rank's bare tag (`f__`) included, followed by the count of lines per
  file, for example `f__ (secondary 1); f__fA (primary 2)`.
- **I2:** detail is `n lines`.
- **I4:** label is the tag of the first empty rank in the id's smallest lineage with a
  gap, and detail is that lineage.
- **I6** (new), one row per (file, id): label is the most general invalid value with
  its tag, and detail is miint's.

##### Differences from today

- **What I1, I2 and I4 report** stays the same on any build, row for row. The tests
  below pin it. On when, the parity tier checks ref1's baseline (it violates I1) and
  that the reference build holds every invariant.
- **`miintax check` refuses lines that `parse_lineage` refuses,** which today's checks
  read:
  - `s__ epithet`, a species with no genus, which is already a gap (I4);
  - a label with whitespace after its tag;
  - a label with a second tag.

  These are malformed lines (exit 2), where today they are violations, or are read
  without comment.
- **`miintax check` reads `g__G ; …` as `G`,** one label with `g__G`, where today's I1
  counts two. miintax never writes such a line.
- **I6 fires only in a build.** In `check`, `parse_lineage` refuses or trims every name
  that would be one first. A non-ASCII space at a name's end passes both (the REQUEST).

##### Tests

**Expected values that change** (the user, 2026-12-01). Each gains I6, the one
change to a list of every invariant:
- `test_summary_counts_each_invariant` gains `("I6", "every name is one tax2tree
  accepts", 0, [])`;
- `test_the_report_states_each_invariant_with_examples` gains the line `I6 every name
  is one tax2tree accepts: holds`;
- `test_check_exits_0_when_every_invariant_holds` (`test_cli.py`) gains the same line;
- `HOLDS` in `test_parity_invariants.py` gains the I6 row.

No I1–I4 value changes. The I1–I4 tests run unchanged, through `check`'s path.

**Refined at red** (to note at the stop):
- `check_invariants(con, taxa=None)`: without `taxa` it reads `lines` with
  `parse_lines`, which is `check`'s path. So `cli.py` and the tests' `check()` helper
  are unchanged.
- The build's check step is `output.check_outputs(con)`, called by `build_outputs`, so
  a test can give it taxonomy tables made by hand.

New tests (red):
1. **I6:** a taxonomy given as columns, with names ending in a space, starting with a
   rank prefix, or holding `;`. It gives one I6 row per (file, id), with the most general
   such name as the label and miint's detail.
2. **I6 in the report and the exit status:** `summary`, `report` (`I6 every name is one
   tax2tree accepts: holds`) and `enforce_invariants`. A build that violates I6 writes
   no file; `--allow-violations` logs it.
3. **The build checks its taxonomy tables:** a primary row with species ` bar` and no
   genus gives I4 and I6, not a parse error.
4. **`check` refuses unreadable lines:** `s__ bar`, `g__ gA` and `s__g__x` raise
   "malformed", naming every id and quoting `parse_lineage`. `miintax check` exits 2.
5. **`check` reads a line as `parse_lineage` does:** `g__gA ; s__gA sA` and
   `g__gA; s__gA sA` give one label.
6. **A kind it doesn't map raises:** a `taxa` relation with an empty id gives
   `invalid_id`, and `check_invariants` raises, naming it.
7. **The minimum is v1.2.0,** the first release with `taxonomy_violations`.
   (`test_miint_functions_lists_…` already requires `MIINT_FUNCTIONS` to list every
   function the code calls.)

##### Process

Red, green and refactor, each with its commit and stop, on teedee's unit tier.
Refactor: the docs above and mutants:
- each kind's mapping;
- the per-file count of I1's detail;
- I4's label from the smallest lineage;
- I6's most general value;
- the unmapped-kind raise;
- `parse_lines`' `TRY`;
- the build's `line_taxa`;
- the minimum.

Then on when:
- the parity tier, with ref1 and the reference build checked by `test_parity_invariants`;
- a reference build: files byte-identical to M13's, `invariant_violations` empty, and
  `miintax check` exits 0.

Then the review of the whole milestone, `/code-review` on `main..miintax`; the user's
review; the squash into `M14: Move reusable pieces into duckdb-miint`; and `main`
fast-forwarded.

#### M14 Part 2 result

Red `338eba1`, green `7a6f471`, then refactor. All on teedee, with miint v1.2.1.

- **I1–I4 are unchanged.** A seeded scratch script on teedee (seed 20261201) generated
  300 random outputs:
  - 1–39 lines each, ids `X0`–`X24` in either file;
  - names from small alphabets;
  - ranks left empty at random, or cut off below the phylum, class, family or genus.

  For each, it compared the I1–I4 rows of `invariant_violations` from `361646c`'s
  `check_invariants` with green's. They were identical: 2,138 I1, 986 I2 and 2,361 I4
  rows in all. I3's code is unchanged, and every id was a tip.
- **Cost.** The unit tier takes 8.9–9.1 s, against 8.8–9.0 s for `361646c`; runs
  alternated, at a load average of about 25. Green's first runs took 20–39 s at a
  load average of 92–179, from other jobs; under that load `361646c` took as long.
- **On when (2026-12-02),** at `0964195`, with miint v1.2.1 (osx_arm64), the tagged
  build:
  - all tiers pass: 467 tests, parity included, in 48.8 s;
  - the reference build exits 0, with every invariant holding, I6 included, in
    11.2 s. `build_info` records miintax 0.1.0.dev0, DuckDB v2.0.0 and miint v1.2.1;
  - M13's build (`3ac2b4b`, from a worktree) took 11.6 s. Its files are
    byte-identical to M14's: 28,800 primary and 2,574 secondary lines. `miintax diff`
    reports both identical and exits 0;
  - `miintax check` on M14's files exits 0, with I1–I4 and I6 holding.

  This also checks Part 1's refactor.
- **A pitfall, now in CLAUDE.md.** The first M13 build ran M14's code: it was started
  from the main clone with `PYTHONPATH` set to the worktree. `python -m` and `-c` put
  the current directory ahead of `PYTHONPATH`, and its `build_info` table, which M13
  doesn't write, gave it away. It was built again from inside the worktree.

##### Deviations

- **`check_invariants(con, taxa=None)` and `output.check_outputs(con)`**, as noted at
  red; `cli.py` is unchanged.
- **An unreadable line's error** gives the count and up to five ids, as
  `check_lines`' does, rather than every id.
- **Four expected values gained I6,** as the user allowed (the plan's Tests).

##### Mutation checks

Each mutant was applied to the source and the unit tier run. All 18 are killed.

| Area | Mutants | Killed by |
|---|---|---|
| Each kind's mapping | `gap` and `invalid_value` swapped; I2 over both files; each file's call keeping the kinds found over both; rows keyed by id | the I4 and I1 tests, `test_clean_lines_have_no_violations` and the build tests |
| The unmapped-kind raise | each file's other kinds dropped; the raise skipped | `test_a_violation_kind_the_check_doesnt_know_raises` |
| I1's detail | one line counted per file; a parent tagged with its own rank; an empty parent not a bare tag | `test_i1_a_label_under_two_parents`, `test_i1_counts_an_empty_rank_as_a_parent` and the CLI's check test |
| I4 | the label from, or the lineage shown, the largest lineage | `test_i4_counts_an_id_once_per_file` |
| I6 | the most specific value; the name as the detail | `test_i6_a_name_tax2tree_would_refuse` |
| `parse_lines` | `TRY` finding nothing; one id named | `test_check_refuses_a_line_parse_lineage_cant_read` |
| The build | its lines read back | `test_a_build_checks_its_taxonomy_tables` and the build tests |
| The minimum | v1.1.0; `taxonomy_violations` not required | the minimum test and `test_miint_functions_lists_the_miint_functions_miintax_calls` |

##### Tests

On teedee, 445 pass and the 22 parity tests skip.

#### M14 review

`/code-review medium` on `main..miintax` (`68162d6`, 2026-12-02) reported 8 findings,
unverified. Each was checked against the code, and the user decided the dispositions
(2026-12-02). Review red adds a failing test for each fix; review green fixes them.

**Fixed:**
1. **A miint that won't load was no longer reinstalled.** M13 retried `INSTALL` and
   `LOAD` together with `FORCE INSTALL`, and raised `MiintUnavailable`. Part 1 moved
   `LOAD` out of that retry. So a damaged file, from an interrupted download, failed
   every connection with DuckDB's bare error, since `INSTALL` does nothing while a file
   is there.
2. **A GTDB name miint can't split became NULL silently.** GTDB defines the label rules
   `gtdb_label` applies, so such a name now fails the build, naming the accession and
   the name. GTDB r232 has none (Part 1's measurement). LTP's names that miint can't
   split stay NULL, as pltax left them.
5. **Every DuckDB error while reading GTDB was reported as "a GTDB lineage can't be
   read".** An interrupt or running out of memory was relabelled as a data problem.
   Unreadable lineages are now found first with `TRY`, counted and named by accession,
   and any other error is raised as it is.
7. **`conflicts()` compared a species with the genus written in it.** That contradicts
   the rule that a species goes by its lineage's genus. As in M13, it now compares the
   epithet, suffix included. No current caller compares an LTP-written species, so no
   output changes.

**Dismissed:**
3. **`miintax check` refuses `s__ epithet`, which a build writes with
   `--allow-violations`, and `parse_lineage` trims whitespace the build reports as I6.**
   This is the behavior the user chose on 2026-12-01 (Part 2's plan, "Differences from
   today").
4. **`build_info`'s miintax version is the installed distribution's.** It is
   `0.1.0.dev0` at every commit, so it couldn't identify one anyway. Running without
   `pip install` isn't supported, and would fail loudly. Recorded for release
   packaging, a non-goal.
6. **A repository serving builds that aren't releases makes every connection reinstall
   miint, then fail.** This only happens with a misconfigured repository. Each attempt
   fails loudly, naming it, and pytest stops in its controller before any worker
   starts. Changing it would change two expected values.
8. **The exact pass's tie-break now orders whole-name structs.** It can't decide
   anything. The candidates are GTDB lineages, and distinct GTDB lineages cut at a
   rank have distinct GG2 strings, since GTDB's epithets are one word and its species
   name the lineage's genus. Part 1's prototype found every table equal to M13's.

**Review green (2026-12-02):**
- Fix 1: `_install` closes the connection whose `LOAD` failed and runs `FORCE INSTALL`
  and `LOAD` on a fresh one; if that fails too, `MiintUnavailable` gives both errors.
- Fixes 2 and 5: `lineage.unreadable` finds every lineage `parse_lineage` can't read
  with `TRY`, then reruns the first for its reason; `miintax check`'s `parse_lines`
  uses it too. `lineage.unsplit_names` finds, after parsing, the names `gtdb_label` or
  `gtdb_species_label` can't split. `_load_gtdb` raises on either, counting and naming
  them, and no longer catches DuckDB's errors.
- Fix 7: `conflicts()` compares a species' epithet and its suffix with `IS DISTINCT
  FROM`.
- Fix 2 contradicted `test_a_record_whose_labels_dont_parse_is_kept`, which kept a
  GTDB record whose phylum and class miint can't split. With the user's permission
  (2026-12-02), it became `test_a_record_whose_labels_dont_parse_fails`: the build
  stops, counting both names and naming each.
- The unit tier: 451 pass, 22 parity tests skip, in 8.8 s (the base commit, back to
  back: 8.6 s).

### M15: Genus matches without a type genome

*Status: done (2026-12-04); reviewed and approved. Plan: required, approved on
2026-12-03 with the expected values it lists: its genus checks, then the names it
added the same day ("Names"). Q19–Q22 were answered on 2026-12-03 (below). Red
changed 7 unit test cases, and green and review green changed parity values and added
the excluded set N, each with the user's permission as measured. The measurements ran
on teedee, whose copy of the reference inputs is in `~/dev/miintax-measurement-data/`.
The phase commits are on `m15-phases-backup`. The ledger is M16.*

**Exit met:** every tier passes (522 tests). A reference build's files
(`builds/m15-review`) are byte-identical to the prototype's (`builds/v4`). Against
M14's, 295 primary lines change, and the secondary file loses 21 lines and changes 36,
each explained below ("M15 plan", "Names"); I1–I4 and I6 hold, and `miintax check`
exits 0. The review's fixes change no output on the reference inputs.

**Green, as specified at red** (2026-12-03). Red's 37 failures were to pass by:
- **Genus check, `phylo.py`:** a step in `phylo_pass` after the placements
  (`_build_name_assignment`) and before `_build_consensus_cases`. Rows: `name_assignment`
  at rank genus with method `exact` or `ncbi_synonym`, joined to `nearest_genome` and
  the nearest genome's `gtdb_lineage`; records off the tree get no row. Outcome:
  `tied` where `n_tied > 1`; `no genus` where the nearest genome has none; `agrees`
  where `n_alternatives = 1` and it carries the genus; `chosen` where
  `n_alternatives > 1` and exactly one `exact_candidates` row at genus (any method)
  has the nearest genome's genus, which the row takes; else `cut`, below the deepest
  rank above genus the row shares with the nearest genome (`at_rank` and
  `scrub_below`). `chosen` and `cut` set `lin` and `rank`, and NULL
  `matched_gtdb_id`; method and `n_alternatives` stay. `genus_checks(id, method,
  genus, gtdb_id, nearest_genus, outcome, rank)`: `genus` is the match's before the
  check, `rank` the row's after. Log the outcomes per method.
- **N1, `exact._build_ltp_taxa`:** also a row at species for the binomial as written
  (`gtdb_species_label(species)['genus_base'] || ' ' || split_part(epithet, ' ', 1)`)
  and at genus for its genus, where they differ from the lineage's.
- **N2, `typestrain._link`:** each record's forms, the lineage's key and the written
  one; the first form NCBI knows at rank species, ordered by scientific name first,
  then the written form; M9's name-class rule within it. `type_strain_genomes` gains
  `name`, the form that linked.
- **N3, `corrections.follow_current_names(con)`,** called by `pipeline.build` after
  `correct_ltp`: `ltp_name_forms(id, form, name, genus, ncbi_status, current)`, form
  `written` or `lineage`, `ncbi_status` `scientific name`, `other name` or
  `unknown`, for records whose two forms differ. Where the written form is a
  scientific name and the lineage's isn't, `ltp_lineage.lin` takes the written genus
  (`struct_update`), and that form is current; the `lineage` string is kept.
- **N4, `output.py`:** after `_build_secondary_fill`, `secondary_names(id, written,
  line_genus, source, name)` for its rows with a species: `written` is LTP's
  binomial, `line_genus` the base of the line's genus; source `LTP` (the written
  genus is the line's), `NCBI` (a two-word name of the record's taxa, found through
  both forms as in N2, whose genus is the line's; scientific name first, then name),
  `GTDB` (exactly one species with that genus base, the record's first epithet word
  and no epithet suffix) or `none`. NCBI and GTDB names replace the fill's species;
  `none` NULLs it, so `taxonomy_secondary` drops the line.
- **Then:** remove `test_exact`'s D3 tag; the docs the plan lists; a reference build
  on teedee (`builds/`, the command in CLAUDE.md), diffed against the prototype's
  full build, `builds/v4`, and against `builds/m14`. N1 takes its forms from
  `ltp_lineage` after N3, the prototype before it, so N3's records may differ: explain
  any difference. Run the parity tier (`MIINTAX_PARITY_DIR=~/dev/miintax-measurement-data/miintax-parity`),
  and report its new numbers to the user before writing them into the parity tests.
  Commit `M15 green: …`; stop.
- **The prototypes** are in `~/dev/miintax-measurement-data/m15-prototype/`:
  `proto2.py DATA PREFIX check forms current names` builds the full prototype (as
  `v4`); `m15check_plugin.py` patches the genus check into pytest (`-p`). The other
  builds in `builds/` are intermediate, and can go with the user's permission.

**Green, done and measured** (2026-12-03). The parity values below, and set N, were
approved by the user the same day and written into the tests.
- **One deviation:** `follow_current_names` builds `ltp_name_forms` before N3 changes
  any genus, and N1, N2 and N4 read both forms from it, as the prototype did. Read
  from `ltp_lineage` after N3, the forms would lose the lineage's form of N3's 49
  records, and LC002525 (*Piscinibacter sakaiensis*, filed under *Ideonella*) is
  placed in GTDB's *Ideonella_A sakaiensis* only through it. So the exact pass reads
  `ltp_name_forms`, and the tests' `tables()` and the parity fixtures run
  `follow_current_names`, as `build()` does. N2 and N4 share `ltp_name_taxa`, each
  record's taxa through the first form NCBI knows; the prototype's N4 looked up every
  form, with the same files.
- **Reference build** `builds/m15-green`: both files are byte-identical to `v4`.
  Against `m14`, 295 primary lines change, and the secondary file loses 21 lines and
  changes 36. I1–I4 and I6 hold; `miintax check` exits 0.
- **Unit tier:** 482 pass in about 12 s (M14: 451 in 10.2 s; the budget is 10 s).
- **Parity:** `test_parity_exact` and `test_placements_agree_with_type_strains` don't
  change. Four tests do, with these values:
  - `test_every_difference_from_pltax_is_explained`: a new category, "the tree cuts a
    genus match" (490: 466 fallbacks, 24 synonyms), out of "same" (19,268 → 18,778).
  - `test_the_final_assignment_by_method`: `ncbi_synonym` 1,224 → 1,223, `consensus`
    201 → 202 (AB021393; the consensus now takes over 11 synonym matches).
  - `test_the_build_matches_pltax_outside_the_excluded_ids`: A 350 → 354 (four
    two-form records whose forms both match, all ending with their type strain), P
    666 → 1,150 (485 genus matches cut or chosen, one record matched by its other
    form, two moved to C), T 2,906 → 2,904 (one cut record's type strain now changes
    it; three moved to C), C 29 → 78 (N3's 49). Primary: (28,800, 29,625, 3,089,
    3,914, 25,711, 0, 0, 0, True). Secondary: 3 kept lines only ref1 has, the coined
    *Roseinatronobacter barguzinensis*, *Pararheinheimera coerulea* and
    *P. sediminis* that N4 leaves out. So a new set N, the ids whose secondary
    species N4 renames or leaves out (`secondary_names` source not `LTP`, 34), is left
    out of the secondary file's comparison, as S is. Then: (2,553, 4,897, 581, 2,925,
    1,972, 0, 0, 0, True), and the docstring's 2,323 fewer lines become 2,344.
  - `test_type_strains_decide_most_records`: 17,159 records with a type genome (was
    17,120); `used` 16,985 → 17,025, `name_deeper` 120 → 119; by method `exact` 2,470
    → 2,435, `ncbi_synonym` 128 → 122, `phylogenetic` 633 → 634, `type_strain`
    17,025; tree conflicts at genus 1,367 → 1,369 and species 8,304 → 8,310.

**Refactor** (2026-12-03):
- **The unit tier is back under budget,** 9.1–9.9 s against M14's 9.3–9.6 s, timed
  alternately on a loaded teedee. Each file runs on one worker, so the slowest file
  bounds the tier: `test_output.py` had grown to 14.7 s of CPU. Its `build()` tests
  moved to `tests/test_build.py`, which leaves it 10.7 s.
- **Code:** `SCIENTIFIC` is defined once, in `constants.py`. `follow_current_names`
  finds NCBI's status by a join rather than a correlated subquery. The genus check
  writes `genus_checks` directly and updates `name_assignment` from it, without a
  temporary table. `type_strain_pass` builds `ltp_name_taxa` itself, before the
  link.
- **Logging:** the secondary file's lines by the source of their species name (on
  the reference inputs LTP 2,535, NCBI 6, GTDB 12), and the lines left out for want
  of a published name (6).
- **Unchanged:** a reference build's files, and its M15 tables, are identical to
  green's; every tier passes (504 tests).
- **Then:** the review ("M15 review").

- **Decided (2026-12-03):**
  - **The criterion (Q19, Q20):** the user's words: do "whatever is least likely to
    piss off biologists who care about any of the organisms we're discussing". As
    rules:
    1. **No genus the evidence contradicts.** Where a genus-level match, through a
       synonym or the fallback, is contradicted by the tree, the primary file stops
       at the deepest rank the match and the tree agree on. tax2tree then names the
       tip from the GTDB genomes around it.
    2. **No genus from the tree alone.** miintax never puts a species in a genus
       nobody has published it in, so it doesn't take the nearest genome's genus.
    3. **A genus synonym is used only where the tree agrees.** Of several synonyms,
       only the one the tree agrees with is used, and none if the tree agrees with
       none or with more than one.
    4. **The published name is kept.** The secondary file keeps the record's species
       from LTP, so its validly published name reaches tax2tree.
    5. **Every cut and choice is recorded** in the database, with its reason.

    "Contradicted by the tree" starts as §3.6's test, the nearest GTDB genome
    carrying another genus. The measurements may show it needs to be stricter.
  - **The secondary file stays (Q21).** It is tax2tree's `--secondary-taxonomy`.
    After decorating the tree from the primary file, tax2tree backfills a tip's ranks
    below the most specific name its decoration put above the tip, from the tip's
    secondary line. It skips a tip whose parent spans several species
    (`t2t/nlevel.py`, `backfill_from_secondary`). That is how type strains GTDB can't
    confirm to species get their species names: M14's file has 2,574 lines, each
    complete through species. Whether M15 needs a new secondary rule is for the
    measurements: §3.6's rise of I1 to 77 was on M8's fill, before M11 took GTDB's
    lineage above the most specific LTP label GTDB uses.
  - **Measurements run on teedee (Q22).** The user copies the reference inputs there.
  - **Approved (2026-12-03):** the plan's genus checks, and the parity tier's expected
    values they change.
  - **Invented binomials are fixed in M15** (the user: "we need a solution sometime,
    why not do it now?"). By the same criterion ("do what is right that is least likely
    to piss off a biologist who studies those organisms"), a species goes by its
    published name, and **where no published name fits the line's genus, the species
    is left out**, so the record has no secondary line.
  - **A public ledger** (the user): "we need an output ledger about what's going on
    that can be shared publicly. the output ledger must be self-describing, include
    evidence, exact accessions if appropriate, etc." It is M16 (the user, 2026-12-03);
    M15 keeps the evidence for each of its decisions in the database, for it.
  - **Approved (2026-12-03):** the names, N1–N4, and the expected values they change.

- **Goal:** fix D3 and D16 for the LTP records whose type strain has no GTDB genome.
  M9 fixed both for the records with one (2026-11-13), and M11 recorded the rest for
  later. Both defects come from a genus-level match that rests on a name, not on the
  organism:
  - **D3:** a genus-level NCBI synonym. Where the record's genus is one GTDB has split,
    a synonym names one piece of the split, often a small one. Where several synonyms
    are GTDB genera, the choice is arbitrary: miintax takes the first GG2 string and
    records `n_alternatives = 2`.
  - **D16:** the fallback from a species that doesn't match to its genus name. Where
    GTDB has moved the species to another genus and kept the old one for the rest,
    the record gets the wrong genus.
- **The evidence so far** (§3.4, §3.6). It was measured on M8's files, and scored on
  the records that do have a type genome, as a proxy:
  - Genus-level synonym matches agree with the type strain at genus for 15 of 220
    tips. The nearest genome separates them: where it carries the synonym's genus, 11
    are right and 2 wrong; where it carries another genus, 4 are right and 203 wrong.
  - Unambiguous genus synonyms are wrong too: 23 of 35 disagree with the type strain
    (§3.4).
  - The exact genus fallback: where the nearest genome carries the genus, 619 agree
    with the type strain and 24 conflict; where it carries another genus, 57 agree
    and 181 conflict.
  - On the records without a type genome, cutting a contradicted synonym above genus
    changed 34 tips, with I1 unchanged at 25. Cutting a contradicted fallback changed
    260 tips, and I1 rose from 25 to 77. The secondary file wrote LTP's genus back
    for 243 of 248 such tips, under a second parent (D9's mechanism).
  - Species-level synonyms are safe, since a species name is tied to its type strain:
    713 of 714 agree (§3.4).
- **Scope:**
  - the exact pass's genus-level matches for records without a type genome: through
    a synonym (D3), and the fallback from an unmatched species (D16);
  - the secondary file's lines for those records where the tree contradicts LTP's
    genus. This is the question M11 left open (§3.6, "The secondary file puts the
    genus back");
  - provenance: whether each such genus was kept, cut or replaced, and why, readable
    in the database;
  - AB936074, *Sphingorhabdus pacifica*, which M11 left with D3 and D16: NCBI's name
    for it is *Parasphingorhabdus pacifica*, a genus GTDB also has.
- **Not in scope:**
  - records with a type genome (M9);
  - species-level synonyms;
  - the 16S check, which needs new inputs;
  - LTP's three irregular lineages (M13, "Recorded for later").
- **Measuring first:** §3.6's numbers predate M9–M14. The plan measures again on M14's
  output, with a prototype of each candidate rule, as M9 did. Then it chooses between
  them. The reference inputs are only on when (Q22).
- **Tests first:** listed by the plan. The tests of the chosen rule replace
  `test_exact`'s D3 tag. The plan lists every expected value that changes.
- **Exit:** as for M9–M13, the invariant report and a `miintax diff` against M14's
  output, with every changed record explained. I1–I4 and I6 hold.

#### M15 plan

*Measured on 2026-12-03, on teedee, against M14's build of the reference inputs
(`builds/m14`). A prototype applies the rules to a copy of that build's database,
reruns the polyphyletic pass's consensus, the type-strain pass and miintax's own
`build_outputs`, and writes the files for `miintax diff` and `miintax check`.*

##### What the tree says about genus matches

Scored, as in §3.6, on the tips with a type genome in use, by whether their
name-and-tree genus is the type strain's:

| Genus match | Nearest genome carries the genus: right / wrong | It carries another genus: right / wrong |
|---|---|---|
| Fallback from the species (D16) | 627 / 17 | 44 / 179 |
| Synonym (D3) | 11 / 2 | 3 / 203 |

- **Ambiguous synonyms** are almost never right: 2 of 194.
- **The test is the nearest genome's genus** (§3.6's). A looser one, no genome in the
  smallest clade holding any carries the genus, separates the same (fallbacks 627 / 20
  and 44 / 176; synonyms identical).
- **No distance cutoff.** The right contradicted fallbacks lie farther from their
  nearest genome (median 19.4, against 6.9 for the wrong), but no cutoff separates
  them: within 10, the rule would keep 8 of the 44 right genera and 69 of the 179
  wrong. A constant tuned to this tree's branch lengths would also tie the rule to one
  tree (G4).
- **Conflicts above genus** are too few to judge: for 14 records the match and the
  nearest genome disagree above genus, and the type strain sides with the name 6
  times, with the tree 7 and with neither once. Rule 1 stands.

##### What changes

The rules apply to the tips whose final lineage is a genus-level name match, with no
type strain in use: 1,296 fallbacks and 43 synonyms, 25 of them ambiguous.
- **The tree contradicts 251 fallbacks and 34 synonyms** (24 ambiguous). 244 of them
  still agree with the nearest genome at family, and lose only the genus. The other 41
  stop at order (20), class (11), phylum (4) or domain (6); one of them, AB021393, is
  extended back to class by its split genus's consensus parent.
- **The largest groups:** 20 *Pseudomonas* records sent to *Chryseomonas*, whose
  nearest genomes are in *Aquipseudomonas*; 10 *Halomonas* (*Modicisalibacter* 5,
  *Vreelandella* 5); 9 *Pedobacter* (*Pseudopedobacter*).
- **One ambiguous synonym** has a nearest genome carrying exactly one candidate's
  genus, the one already chosen, and is kept (rule 3).
- **By the type-genome records' rates,** about 80% of the cut fallbacks, some 200, and
  nearly all the cut synonyms had a wrong genus. About 50 right genera are cut; each
  keeps LTP's genus and species in the secondary file.
- **Records off the tree** (264 genus-level matches) have no tree evidence, and keep
  their match. They are in neither file. No cut tip has tied nearest genomes.

**The prototype's result, against M14:**
- **Primary:** 285 lines change, exactly the cut tips, and nothing else. 251 stay
  `exact` and 32 `ncbi_synonym`; one becomes `consensus` (AB021393), and one
  `type_strain`: a `name_deeper` record whose deeper name was the contradicted synonym.
- **Secondary:** 34 lines change, the cut synonyms. M14 wrote each one's species with
  the synonym's genus, such as *Chryseomonas stutzeri* and *Pseudopelobacter
  acidigallici*, and NCBI knows none of the 34. They become LTP's own binomials, 31 of
  them NCBI names. The 251 cut fallbacks' secondary lines don't change: they already
  carry LTP's genus and species, under GTDB's lineage for that genus.
- **I1–I4 and I6 hold,** and `miintax check` exits 0.
- **Where the rule runs:** in the polyphyletic pass, on `name_assignment`, after the
  placements and before the consensus parent; or after the type-strain pass, on
  `ltp_assignment`. Both give the same files, apart from AB021393's consensus.

##### The implementation

- **`phylo.py`**, a new step after the placements and before the consensus parent:
  `genus_checks(id, method, genus, gtdb_id, nearest_genus, outcome, rank)`, one row
  per `name_assignment` row matched at genus by name, exact or synonym, whose record is
  in the tree. Its outcome is:
  - `agrees`: the nearest genome carries the genus;
  - `chosen`: an ambiguous synonym, where the nearest genome carries exactly one
    candidate's genus, which the row takes;
  - `tied` or `no genus`: the nearest genome is tied with others, or has no genus,
    so it says nothing of the genus, which stands;
  - `cut`: otherwise; the row is cut below the deepest rank it shares with the
    nearest genome, which `rank` records.

  Found writing red: the tree contradicts a genus only through one nearest genome
  carrying another. A nearest genome without a genus (the tiny build's G000000003,
  classified only to phylum) or tied with others (pltax's test tree, with GD at 1.0)
  says nothing of it. No reference record is either, and the prototype's files don't
  change.

  The row keeps its method, takes the new rank and lineage, and loses
  `matched_gtdb_id`. Then the consensus parent runs as before, so a cut record of a
  split genus can take its genus's consensus.
- **The secondary file** is unchanged: a cut record's line keeps LTP's genus and
  species, under GTDB's lineage for that genus.
- **Logging:** the outcomes, per method.
- **Docs:** `phylo.py`'s docstring, DESIGN §3.3 (D3, D16), §3.5, §4.6 and M15's result,
  and `test_exact`'s D3 tag, which goes.

##### Tests

- **Red, in `test_phylo.py`:**
  - a fallback the tree contradicts is cut below the family it shares with the
    nearest genome;
  - a fallback the tree agrees with stands;
  - a synonym the tree contradicts is cut;
  - an ambiguous synonym whose nearest genome carries one candidate's genus takes it;
  - one whose nearest genome carries none is cut;
  - a conflict above family cuts at the deepest shared rank;
  - a record off the tree keeps its match;
  - a cut record of a split genus takes its genus's consensus parent;
  - `genus_checks` records each outcome.
- **7 existing unit test cases change, as the user allowed on 2026-12-03:** their
  fixtures put L1's nearest genome in another genus, so its genus fallback is cut to
  the family: `test_a_record_whose_nearest_genome_has_another_label_is_not_placed`
  (2 of its 3 cases), `test_a_label_split_only_outside_the_tree_makes_no_candidates`
  and `test_only_type_strains_of_species_count` (4 cases). The plan had said none
  would; the prototype hadn't been run on the unit tests.
- **Expected values to change, with the user's permission:**
  - `test_parity_build`: the excluded-id sizes and the per-file counts, since the cut
    records join P;
  - `test_parity_phylo`: a new category of explained difference, the tree cutting a
    genus match, taken from "same"; the counts by method (`consensus` gains one); and
    the agreement with type strains in `test_placements_agree_with_type_strains`.

  The exact values are measured at green and reported before they're written.
- **Exit:** a `miintax diff` against M14 like the prototype's, every changed record
  explained above; I1–I4 and I6 hold.

##### Names

LTP gives each record two forms of its name where its binomial's genus isn't its
lineage's: the binomial as written, and the epithet under the lineage's genus. 56
records have two forms. miintax matches, links and writes only the second, a pltax
convention M14 kept so its output would equal M13's. So:
- **It misses species GTDB has.** GTDB r232 has *Bombiscardovia coagulans*,
  *Nocardiopsis alkaliphila* and *Desulfolucanica intricata* as LTP writes them;
  miintax looks for *Bifidobacterium coagulans*, *Nocardioides alkaliphila* (another
  order) and *Desulfolucianica intricata* (LTP's lineage misspells the genus).
- **It invents binomials.** The secondary file writes LTP's epithet under the line's
  genus. 20 of its binomials are neither LTP's, nor NCBI's, nor GTDB's: *Bifidobacterium
  coagulans*, *Enterobacter adecarboxylata* (LTP: *Leclercia adecarboxylata*, whose type
  genome GTDB puts in *Enterobacter*), *Pararheinheimera coerulea*. (The 164 others
  that look new, such as *Alicyclobacillus_I montanus*, are LTP's binomial with GTDB's
  suffix, as GTDB writes its own species.)

**Neither form is always the current one.** NCBI's status of the two, for the 68
records whose lineage has a genus:

| As written | With the lineage's genus | Records |
|---|---|---|
| scientific name | unknown | 38 |
| scientific name | other name | 11 |
| unknown | scientific name | 9 |
| other name | unknown | 4 |
| scientific name | scientific name | 2 |
| other combinations | | 4 |

- KY921599, *Marmoricola endophyticus*: both forms are NCBI scientific names, of
  different species. M14 links the type strain of *Nocardioides endophyticus*, another
  species.
- AF430066: LTP writes *Rhodococcus corynebacterioides*, which the taxdump doesn't
  know; NCBI knows the lineage's form, *Nocardia corynebacterioides*, which links its
  type strain.
- LC002525, *Piscinibacter sakaiensis* (the PET-degrading *Ideonella sakaiensis*):
  only the lineage's form finds GTDB's split species *Ideonella_A sakaiensis* in the
  tree.

**The rules:**
- **N1. Both forms are the record's names.** The exact and polyphyletic passes match
  both, at species and at genus. Two genera found are an ambiguity, which the genus
  check resolves by the tree (rule 3).
- **N2. The type-strain link takes the first form NCBI knows,** its scientific name
  first, then LTP's form as written; M9's rule on name classes applies within it.
- **N3. Where LTP supplies the genus, it is the current one:** for the 49 records
  whose written binomial is NCBI's scientific name and whose lineage's form isn't,
  `ltp_lineage` takes the binomial's genus. It runs after the corrections, and a table
  keeps each change. Writing and keying a species with its lineage's genus stays.
- **N4. The secondary file's species is a published name in the line's genus:** LTP's
  binomial, if its genus is the line's (GTDB's suffix aside); else a name NCBI has for
  the record's taxon (found as in N2) in that genus, its scientific name first; else a
  species GTDB names in that genus with the record's epithet and no epithet suffix;
  else none, and the record has no secondary line.

**Measured, step by step, on top of the genus checks** (a full build each, with the
rules patched in):
- **N1 and N2:** 17 primary lines change, and 15 secondary lines go, since their
  records now reach species in the primary file. 15 records link to their type strain
  and take GTDB's species: *Bombiscardovia coagulans*, *Novipirellula rosea*,
  *Rhodocaloribacter litoris*, the three *Nocardiopsis* (now in
  Streptosporangiales), *Kaistella antarctica* and *K. jeonii* (LTP: *Sejongia*),
  *Natribaculum luteum* (LTP: *Halovarius luteus*), *Halocynthiibacter styelae*,
  *Pseudorivibacter rhizosphaerae*, *Ornithinibacillus caprae*, *Desulfolucanica
  intricata*, *Desulforapulum autotrophicum*, *Fuerstiella marisgermanici*.
  KY921599 links its own type strain (*Marmoricola endophyticus*), and KP899230 is
  placed in *Marmoricola*. No record loses a type strain or a placement.
- **N3:** one secondary line: *Verminephrobacter aporrectodeae*, not LTP's lineage's
  *Verminefrobacter*.
- **N4:** 6 secondary lines go, whose names nobody published: *Enterobacter
  adecarboxylata*, *Gluconobacter thailandica*, *Spirillospora chokoriensis*,
  *Roseinatronobacter barguzinensis*, *Pararheinheimera coerulea* and *P. sediminis*.
  4 take NCBI's name in the line's genus, as before (*Pararheinheimera aquatica*).
  2,561 secondary species are LTP's binomial.
- **Everything, against M14:** 295 primary lines change; the secondary file loses 21
  lines and 36 change. Type strains in use: 17,025, from 16,985. I1–I4 and I6 hold,
  and `miintax check` exits 0.

**AB936074,** *Sphingorhabdus pacifica*, which M15's scope names, stays as it is. Its
primary line stops at family, and its secondary species is LTP's binomial in the one
piece of *Sphingorhabdus* its lineage allows, *Sphingorhabdus_B pacifica* (N4). NCBI's
current name, *Parasphingorhabdus pacifica*, isn't a GTDB species, and its nearest
genome is in neither genus (Alg239-R122).

**Implementation:** N1 in the exact pass's `ltp_taxa` (a second row at species and
genus); N2 in `typestrain._link`; N3 in `corrections.py`, after the corrections, with
`ltp_name_forms(id, form, name, genus, ncbi_status)` and the genera it changes; N4 in
`output.py`, with `secondary_names(id, written, line_genus, source, name)`.

**Tests, red:** each rule with its cases (the six records above are the models);
N4's order, and a record whose species no source names has no secondary line.

**Expected values to change, with the user's permission:** besides the genus checks':
- the parity tier's set C (records whose parsed lineage differs from pltax's) gains
  N3's records;
- `test_parity_build`'s set T and counts, and `test_parity_phylo`'s, grow with the
  type strains and placements N1 and N2 add.

No unit test's expected value changes: `format_gg2`, `taxon_value` and the polyphyly
keys still use the lineage's genus.

#### M15 review

`/code-review` on `main..miintax` (`7c9b6c9`, 2026-12-03) reported 14 findings, 8 of
them important. Each was checked against the code and measured on a reference build
(`builds/m15-refactor3`, whose files and M15 tables equal green's). All 14 are real;
fixing them changes nothing on the reference inputs, where most need two-form records
or a corner case they don't have. The user approved the dispositions (2026-12-04),
and chose (A) for F2 and F5. Review red adds a failing test for each fix; review
green fixes them. No existing expected value is to change.

**To fix:**
- **F1. A form's exact match blocks the other form's placement.** Where one form's
  genus is a monophyletic GTDB genus and the other's is split, the exact match closes
  the split genus's candidacy, so the tree can't place the record in its piece, and
  the genus check then cuts the exact genus: a regression from M14 in principle. On
  the reference inputs HM357233 and LC002525 lose such a candidacy, without effect
  (a type strain; a placement at species). Fix: an exact match at the candidate's own
  rank, which is always the other form's, no longer closes it; the placement, name and
  tree together, comes first.
- **F2, F5. Ambiguities the tree doesn't settle keep an arbitrary pick.** Species
  ambiguities, two forms that are both GTDB species, aren't checked; and an ambiguous
  genus match stands where the nearest genome is tied or has no genus. On the
  reference inputs, none (the 3 species ambiguities end with their type strains).
  The user's choice (A): the tree settles every ambiguous name match, at species as at
  genus. The record takes the one candidate its nearest genome carries; where the
  genome is tied or has no label at the rank, it keeps only the ranks all its
  candidates share; where the genome carries another taxon, the approved cut stands.
  The species checks go in `species_checks`, as the genus checks in `genus_checks`.
- **F3. The consensus replaces ranks the tree confirmed.** A cut row keeps the ranks
  its name and its nearest genome share, but `consensus_cases` treats it as a name
  match and replaces it where the consensus conflicts. None on the reference inputs.
  Fix: a cut row that conflicts stands, as a placement does, with the outcome
  `cut kept`.
- **F4. N4 takes any NCBI name class.** `includes` and `in-part` name other taxa, and
  a misspelling isn't a published name. The 6 NCBI-named lines use a scientific name
  or a synonym, but the candidates include `includes` (4), `in-part` (1) and
  `equivalent name` (27). Fix: a scientific name, then a synonym, nothing else.
- **F6. N3 changes the genus and keeps the old genus's ranks above it.** 6 of N3's 49
  records sit under another family than LTP's other records of their new genus
  (*Staphylococcus shinii* under Stappiaceae, four *Nocardiopsis* under
  Nocardioidaceae, *Ornithinimicrobium sediminis*). None has a secondary line, so I1
  holds; it would break where one had. Fix: as for M13's renamings, the ranks above
  come from LTP's records of the new genus where they all agree.
- **F7. N4's GTDB source compares the genus's base name only,** so a line in gB_A
  could take GTDB's gB_C sN and be written gB_A sN. None on the reference inputs.
  Fix: GTDB's genus must be the line's.
- **F8. A contradicted genus is cut though another candidate agrees with the tree.**
  Where the exact genus is unambiguous and the record's synonym genus is the one its
  nearest genome carries, rule 3 says the synonym is used. One record on the
  reference inputs (JN620361), without effect. Fix: the row takes the one candidate
  genus, of either method, the genome carries, whether or not the match was
  ambiguous.
- **F9. An NCBI name miint can't read** (an apostrophe, an accent) would be written as
  a bare `s__`. Fix: only names `gtdb_species_label` reads count.
- **F10. An NCBI name replaces a species anchored to GTDB's label.** 2 lines on the
  reference inputs, where NCBI's name is GTDB's species (*Pseudaminobacter soli*,
  *Halarcobacter ebronensis*). Fix: GTDB's species in the line's genus comes before
  NCBI's name; the 2 lines are unchanged.
- **F11. A match cut to no shared rank keeps its method,** with no lineage. None on
  the reference inputs. Fix: the record is unassigned; `genus_checks` says why.
- **F12. A chosen row keeps its method** though its lineage can come from the other
  method's candidate. Fix: the chosen candidate's method, and `n_alternatives` counts
  the lineages the tree chose among.
- **F13. Rank names written into new SQL** (`'genus'`, `'species'`). Fix: from
  `miintax.constants`, in M15's code.
- **F14. A test docstring cites a milestone** ("M14 wrote …"). Fix: say the thing.

**Review red (2026-12-04):** 18 new test cases, each failing for its finding: in
`test_phylo.py`, F1, F3, F5 (tied, no genus), F8 with F12, F11, and F2 (`species_checks`:
chosen, cut, tied, no species); in `test_output.py`, F4 (four name classes), F7, F9
and F10; in `test_corrections.py`, F6. The 482 other unit tests pass, so no existing
expected value changes. F13 and F14 need no test. That held for the unit tier only:
the parity tier wasn't run, and F8 changes it (below).

**Review green (2026-12-04):** the fixes as listed. Every tier passes (522 tests). The checks are one function, `_check_names`, run at genus and then at species.
- **Reference build** (`builds/m15-review`): both files byte-identical to green's.
  The tables differ from green's only as the fixes say: `ltp_lineage` for 8 records
  (F6: the 6 above, and LC002525 and OM691518, whose new genus's other LTP records
  agree above it), with their `ltp_taxa` and X97887's exact match; `name_assignment`
  for 4, JN620361 taking its synonym genus (F8) and three species ambiguities
  (HQ392507, MT576554, KY921599) cut to the genus they share with the nearest genome
  (F2), all four ending with their type strains; and `secondary_names` for 2, whose
  names come from GTDB rather than NCBI, unchanged (F10). The log: genus checks chosen
  1 exact and 4 synonym, species checks cut 3; secondary names LTP 2,535, GTDB 14,
  NCBI 4, left out 6.
- **Parity, as the user approved (2026-12-04):** F8 moves JN620361 from a cut genus
  to its synonym genus, with `n_alternatives` 2:
  - `test_every_difference_from_pltax_is_explained`: "the tree cuts a genus match"
    490 → 489, and a new category, "the tree chooses another of its candidate
    genera" (1, JN620361).
  - `test_the_final_assignment_by_method`: `exact` 17,048 → 17,047, `ncbi_synonym`
    1,223 → 1,224.
  - `test_the_build_matches_pltax_outside_the_excluded_ids`: A 354 → 355 and P
    1,150 → 1,149 (JN620361); T 2,904 → 2,906 (HQ392507 and KY921599, whose type
    strains now change the genus their species check left them). The files'
    comparisons don't change.
- **The unit tier takes 11.8–12.8 s** on a lightly loaded teedee: review red's 18
  cases went to `test_output.py` (9.4 s serially) and `test_phylo.py` (7.9 s), the
  two slowest files. The user raised the budget to 15 s for now (2026-12-04, §5.1);
  splitting those files is the way back under 10 s.
- **Then:** the user's review, and the squash into `M15: Genus matches without a
  type genome` (2026-12-04).

### M16: A public ledger

*Status: done (2026-12-07); reviewed and approved. Plan: required, approved on
2026-12-04 with the one expected value it changes. Q23–Q25 were answered on
2026-12-04 (below), the plan's Q26 and Q27 the same day, and Q28–Q32 during red, green
and refactor. The review changed two expected values with the user's permission:
AB000041's and AB000042's decisions, in the consensus's short form. The measurements
ran on teedee, whose copy of the reference inputs is in
`~/dev/miintax-measurement-data/`; the last reference build is `builds/m16-review2`.
The phase commits are on `m16-phases-backup`.*

- **Goal:** with every build, a ledger that can be shared publicly: what was done to
  each record and why, self-describing, with its evidence and exact accessions (the
  user's words: "the output ledger must be self-describing, include evidence, exact
  accessions if appropriate, etc.").
- **Today:** `provenance` (method, rank, n_alternatives, matched genome) is only in
  the database; the evidence (type genomes, nearest genomes, NCBI names, corrections,
  genus checks, secondary names) is spread over its tables; `miintax diff --details`
  says what changed between two builds, not why.
- **Decided (2026-12-04), the user:**
  - Q23, the format: TSV, with no Frictionless `datapackage.json` beside it; the
    TSV describes itself. The user: "lets just make our ledger not suck."
  - Q24, the unit: a row per record, its final lineage and every decision on it.
  - Q25, the contents: every record, LTP's and GTDB's genomes alike; the inputs'
    versions; and their checksums.

#### M16 plan

*Measured on 2026-12-04, on teedee, with a prototype (`m16-prototype/ledger_proto.py
BUILD.duckdb OUT.tsv`) that builds a ledger from a build's tables, here
`builds/m15-review`'s.*

##### What the prototype shows

- **Every record:** 921,627 rows, 20,286 LTP records and 901,341 GTDB genomes, of which
  17,623 and 11,177 are tree tips. Built and written in 0.5 s.
- **Size:** 228 MB as text, 19.5 MB gzipped. The GTDB genomes outside the tree, a line
  each, make most of it.
- **Every decision is in the build's tables already:** the corrections, the name forms,
  NCBI taxa, type genomes and the type-strain outcome, the name match, the nearest
  genome, the placement, the checks, the consensus parent and the secondary name. A
  row joins them by id. What a build doesn't record yet is its inputs: their sources,
  releases, sizes and checksums.
- **Checksums are cheap:** DuckDB's `sha256(content) FROM read_blob(path)` hashes every
  reference input, 386 MB, in 0.7 s, and agrees with `sha256sum` and GTDB's
  `SHA256SUMS`.
- **The prototype's decision column is too terse to be useful.** AB331730 says "GTDB
  lineage of its type strain genome": it doesn't say that its two type genomes agree
  only to genus, or that no species is published for it in *Spirillospora*, which is
  why it has no secondary line. The plan's decision column says what happened, step
  by step, as the templates below do.

##### The file

`<prefix>.ledger.tsv.gz` (Q26), written by `write_outputs` beside the two TSVs, and only
when they are written. UTF-8, tab-separated, gzipped. Readable with `zcat`, and with
DuckDB as `read_csv(path, delim = '\t', comment = '#', header = true)` (checked on
DuckDB 2.0).

**The header block,** lines starting with `# `, says what the file is, so it can be
read alone:
- what the file is, in a sentence; the build's prefix and when it was written (UTC);
- the software: miintax's, DuckDB's and miint's versions (`build_info`);
- each input: its role (GTDB metadata, LTP, NCBI taxdump, tree, LTP corrections), its
  source (a path, a URL or a release), its release where known, its size in bytes and
  its SHA-256;
- each output file written with it: its name, size and SHA-256;
- the invariants: "all hold", or, written with `--allow-violations`, each violated
  invariant and its count;
- the rows: how many, of LTP and of GTDB;
- each column: its name and meaning, and how an empty field reads;
- each value of the coded columns (`method`, `type_strain`, the check and consensus
  outcomes, `secondary_name`'s sources): what it means.

Then one header row, then one row per record: LTP's records first, then GTDB's
genomes, each by id.

**The columns.** A field holding several values separates them with `; `. An empty
field means the column doesn't apply to the record, which the header block says per
column. No field may hold a tab or a line break; the write fails, naming the ids, if
one would.

| Column | LTP records | GTDB genomes |
|---|---|---|
| `id` | the record's accession, as the tree names it | the tree's name for the genome (G#########) |
| `source` | `LTP` | `GTDB` |
| `accession` | the 16S sequence's accession | GTDB's genome accession (RS_GCF_…, GB_GCA_…) |
| `name` | the species as LTP writes it | GTDB's species |
| `input_lineage` | LTP's lineage as written, before corrections | GTDB's taxonomy string |
| `in_tree` | `yes` or `no` | `yes` or `no` |
| `primary` | the primary file's lineage, or empty | the same |
| `secondary` | the secondary file's lineage, or empty | empty |
| `method`, `rank`, `n_alternatives` | provenance's | empty |
| `decision` | what happened and why, in sentences (below) | in the tree and written with its own lineage, or not in the tree |
| `correction` | an applied correction: kind, original → corrected, evidence | empty |
| `name_forms` | each form of a name with two (written, lineage), NCBI's status, which is current | empty |
| `ncbi_taxa` | the NCBI taxa its name finds: taxid, name, name class | empty |
| `type_genomes` | its type genomes' accessions | empty |
| `type_strain` | the type-strain outcome, and the rank where the tree conflicts | empty |
| `name_match` | the exact pass's match: method, rank, taxon, and k of n where ambiguous | empty |
| `nearest_genome` | accession, genus, species, distance, ties | empty |
| `placement` | the placed rank, the piece, the genome beside it | empty |
| `checks` | each genus or species check: the taxon, the outcome, the rank kept | empty |
| `consensus` | the consensus parent's outcome and rank | empty |
| `secondary_name` | the secondary species' source (LTP, GTDB, NCBI, none) and name | empty |
| `used_by` | empty | the LTP records it is a type genome of, and the nearest genome of |

**The decision column** reads as a few sentences, built from fixed templates in the
order the build decides. Its exact words are fixed by the tests. For example:
- a correction: "LTP's Staphylococcus urealyticus is corrected to Staphylococcus
  ureilyticus.";
- a followed name: "LTP files it under Nocardioides; its name as written, Nocardiopsis
  alkaliphila, is NCBI's scientific name, so it takes Nocardiopsis.";
- a type strain: "GTDB has 2 genomes of its type strain (RS_GCF_039529475.1,
  RS_GCF_041463695.1), linked through NCBI taxid 454156, Actinomadura chokoriensis;
  they agree to genus, which it takes.";
- a name match and its check: "Its species isn't in GTDB; its genus, Sulfolobus, is.
  Its nearest genome, RS_GCF_000011205.1, is in Sulfurisphaera, so it keeps only the
  family they share.";
- a placement, the consensus parent, a synonym chosen by the tree, an unassigned
  record: one template each;
- the lines: "Written to the primary file to family; its secondary line completes it
  from LTP, with LTP's species." / "No species is published for it in Spirillospora,
  so it has no secondary line." / "Not a tip of the tree, so not written."

##### The inputs

`build()` records `build_inputs(role, source, release, path, bytes, sha256)`: each input
read, with the file actually read. For a local file, its path and its bytes' SHA-256,
from DuckDB's `read_blob`. For the release shortcuts:
- GTDB: miint keeps the release's files as served in miintax's cache; they are hashed
  there.
- LTP: the release's csv is cached as parquet. The csv's SHA-256 is computed when it is
  downloaded and kept in the parquet's metadata, beside its URL, which the cache
  already keeps.
- NCBI, with no taxdump given: miint would read its current dump from a cache whose
  path it doesn't expose (no setting, no function). So miintax downloads the current
  dump itself, once a day, into its cache as `ncbi/taxdump-YYYY-MM-DD.tar.gz` (the
  UTC date), as served, and gives miint that path (Q27). A day's dump already cached
  is reused. Its URL is a module constant, which the tests point at a local file, as
  the other shortcuts' are.

The corrections file is an input too, so a build with another corrections file says
so.

##### The implementation

- **`miintax/ledger.py`,** new: `build_ledger(con)` creates the table `ledger`, one row
  per record, from the build's tables (as the prototype joins them), and its header
  lines; `write_ledger(con, path, outputs)` writes them. It writes the lines as
  `write_tsv` does, one text column with DuckDB's `COPY`, gzipped, after checking that
  no field holds a tab or a line break.
- **`sources.py`, `pipeline.py`:** `build_inputs`, filled by each loader; with no
  taxdump, `load_ncbi` caches NCBI's current dump and reads that file (Q27), so
  `ncbi_names_query` always takes a path.
- **`output.py`:** `write_outputs` writes the ledger after the two files, with their
  checksums, and only when it writes them; with `allow_violations` the header block
  lists the violations.
- **`cli.py`:** `miintax build`'s help names the ledger.
- **Docs:** DESIGN §4.4 (`ledger`, `build_inputs`) and §4.5 (the ledger's contract);
  CLAUDE.md's build command.

##### Tests

- **Red, in a new `tests/test_ledger.py`,** on the passes' fixtures:
  - every record has one row: each LTP record and each GTDB genome, tips or not;
  - the columns, in order, and the header block's lines: the software, each input
    with its SHA-256 (checked against Python's `hashlib`), each output's, the rows,
    each column and each coded value described;
  - one test per decision path: a correction; a followed name; a type strain used, a
    name going deeper, a tree contradicting the type genome; an exact species; a genus
    fallback the tree agrees with, and one it cuts; a synonym the tree chooses; a
    placement; the consensus parent extending, replacing and leaving a cut; an
    unassigned record; a secondary line named from LTP, GTDB and NCBI, and one left
    out; a record off the tree; a GTDB genome in the tree, used by records, and one
    off it;
  - the file reads back with DuckDB's `read_csv(..., comment = '#')`, row for row;
  - a field with a tab fails the write, naming the id;
  - the ledger is written only with the two files: not while an invariant is violated,
    and with `allow_violations`, saying so.
- **In `tests/test_build.py` and `tests/test_cli.py`:** a build records its inputs
  with their checksums, the release shortcuts theirs, and `miintax build` writes the
  ledger.
- **In `tests/test_sources.py`:** with no taxdump, the current dump is downloaded once
  into the cache under the day's date, reused that day, and read from there.
- **Expected values:** one changes, with the user's permission:
  `test_ncbi_names_query_without_a_taxdump_uses_mints_download` pins miint's own
  download of the current dump, which Q27 replaces; it becomes the cache tests above.
  No other changes. Measured: a pytest plugin
  (`m16-prototype/m16_plugin.py`) makes `build()` create `build_inputs` and
  `write_outputs` write a ledger file, and every tier passes with it (522 tests): the
  tests that check no file is written look for the two TSVs or `out.*` when nothing is
  written, and the ledger is written only with them.

##### Exit

A reference build writes the ledger; it has a row for every record; its header's
checksums equal `sha256sum`'s; its primary and secondary columns equal the two files;
and every tier passes.

##### Decided (2026-12-04), the user

- **Q26, compression:** gzipped, `<prefix>.ledger.tsv.gz` (19.5 MB on the reference
  inputs, against 228 MB as text). `zcat`, `zgrep`, DuckDB and pandas read it directly.
- **Q27, NCBI's current dump:** with no `--taxdump`, miintax downloads the current dump
  into its own cache, dated, and gives miint that path, so every input has a
  checksum.

#### M16 red

*2026-12-04. Three questions came up while writing the tests; the user answered them
the same day.*

##### Decided (2026-12-04), the user

- **Q28, who writes the ledger:** the ledger reads tables only `build()` creates
  (`ltp_raw`, `gtdb_raw`, `ltp_corrections`, `build_inputs`, `gtdb_lineage`'s
  accession), and three tests in `test_output.py` call `write_outputs` on the passes'
  tables alone. So `build()` ends with `build_ledger`, the `ledger` table, kept in the
  database; `write_outputs` still writes only the two files; the CLI then calls
  `write_ledger(con, prefix)`, which hashes the two files and fails, naming the
  missing one, without them. The ledger can't be written without its files, no test
  changes, and there is no path that skips the ledger. This replaces the plan's
  "`write_outputs` writes the ledger".
- **Q29, genomes with only a domain:** they have rows, from `gtdb_raw`, whose decision
  says they are neither written nor searched: Q25 says every record. None are in the
  reference inputs; the tiny build has one.
- **Q30, an LTP release cached before M16:** its parquet has no csv checksum, so it is
  refused, naming the file, as a cache written from another listing is: removing it
  makes the next build download the csv again.

##### The tests

- **`tests/test_ledger.py`** runs three small builds from input files (written by the
  new `input_files.write_inputs`), each once per module, not the passes' fixtures,
  which lack `build()`'s tables: the names build (an exact species, a genus fallback
  the tree agrees with and one it cuts, an unassigned record, a record off the tree,
  a correction, a followed name, GTDB genomes in the tree, off it, and with only a
  domain); the split build (a placement, a synonym the tree chooses, the consensus
  parent extending, replacing and leaving a cut, with a name of two forms not
  followed); the type-strain build (type strains used, with the secondary species
  named from GTDB, from NCBI and not at all; a name going deeper; a tree contradicting
  the type genome). Most path tests compare the whole row, so they fix every column's
  format; the decision's words are fixed there. A scratch run checked that each record
  takes its path in the build's own tables.
- **The header block** is fixed line for line up to the rows: what the file is, the
  build and when it was written (UTC), the software, each input
  (`# input: ROLE; source: …[; release: …]; path: …; bytes: …; sha256: …`, in the
  order GTDB metadata, LTP, NCBI taxdump, tree, LTP corrections), each output, the
  invariants (a summary line, then one per invariant, as `miintax check` words them),
  the rows, and three lines on the format and how to read it. Then one line per column,
  in order, each saying what an empty field means (`# column NAME: … Empty: ….`), and
  one per value of the coded columns (`# value COLUMN = VALUE: ….`).
- **`build_inputs`** is filled by each loader, `load_tree` and `correct_ltp`
  included. A local file's source is the path given and its path the file's absolute
  path; a taxdump directory is the two files miint reads from it, and a GTDB directory
  its metadata files. A GTDB release's source is the server's base URL, its path the
  cached file. An LTP release's source is the listing it was looked up in, and its
  path the csv's URL, since the csv isn't kept: its size and SHA-256 are the csv's,
  kept in the parquet's metadata. NCBI's current dump: `load_ncbi(con, taxdump=None,
  cache_dir=None, url=NCBI_TAXDUMP)`, filed under `utc_today()`; its source is the URL
  and its release the date. `ncbi_names_query` takes a path, always.
- **Expected values:** the one approved change. `test_ncbi_names_query_without_a_taxdump_uses_mints_download`
  is gone; in its place are `test_ncbis_current_taxdump_is_on_ncbis_ftp_server`,
  `test_ncbi_names_query_needs_a_taxdump` and the cache tests. No other existing line
  of a test changed.
- **The red run:** 16 failed and 4 errors (`test_ledger.py` can't import
  `miintax.ledger`; three fixtures can't patch the missing `utc_today`), 500 passed,
  22 parity tests skipped. Run against a stand-in `miintax.ledger`, every test in
  `test_ledger.py` fails on the missing `ledger` table or `write_ledger`, so its builds
  and helpers run. `test_a_build_that_violates_an_invariant_writes_no_ledger` passes
  already, as it must: it guards green.

##### Departures from the plan, besides Q28–Q30

- **No field may hold `#` or `"` either.** DuckDB's reader, as the header block gives
  it, ends a row at a `#` (checked: `see #3` reads as `see `) and reads `"` as a
  quote. The prototype's ledger and the corrections file hold neither.
- **The CLI refuses an existing `PREFIX.ledger.tsv.gz`**, as it refuses the two files,
  so a ledger always describes the files beside it.
- **`secondary_name` is empty for a record off the tree,** which has no secondary line
  to name; `secondary_names` has rows for such records.
- **The decision's templates,** as the tests fix them. One sentence or more per stage,
  in the order the build decides: the correction; the name's two forms (followed or
  not); the placement, or else the name match and the genus or species check; the
  consensus parent; the type strain; the lines. A name match says which ranks below it
  GTDB lacks ("Its species and genus aren't in GTDB; its family, X, is."); a match on
  the other form of a two-form name says so. A placement supersedes the name match in
  the decision; `name_match` still records it.

#### M16 green

*2026-12-06, on teedee.* Every test passes: 553 in the unit tier, in 11.6 s in
parallel, and the 22 parity tests.

##### The reference build

`builds/m16-green`, from the reference inputs:
- **Rows:** 921,627, one per record: 20,286 LTP records and 901,341 GTDB genomes, as
  many as `ltp_raw` and `gtdb_raw` hold. No decision is empty.
- **Checksums:** every input's SHA-256 in the header equals `sha256sum`'s, and the GTDB
  files' equal GTDB's `SHA256SUMS`; so do the two output files'.
- **The lineage columns** equal the two files: 28,800 primary and 2,553 secondary
  lines.
- **The two files** are byte for byte M15's (`builds/m15-review`): the ledger changes
  no output.
- **Size and time:** 19 MB gzipped. `build()`, `build_ledger` included, took 16.5 s;
  `write_ledger` 3.2 s.
- **The decisions,** sampled one per combination of method, rank and outcomes (103
  combinations), read as the templates intend. Two problems, Q31 and Q32 below.

##### Questions for the user

- **Q31, `in_tree` reads as a BOOLEAN.** DuckDB's reader, as the header gives it,
  types a yes/no column BOOLEAN (checked: from 3 rows up), so `SELECT *` gives `true`
  and `false`. `test_the_file_reads_back_with_duckdb_row_for_row` passes only because
  its `COLUMNS(*)::VARCHAR` is pushed into the reader, which then reads text. Options:
  (a) keep `yes`/`no`, say in the header's reading line that DuckDB reads `in_tree` as
  a BOOLEAN, and make the test compare the columns as typed; (b) write `true`/`false`.
  Either changes expected values in `test_ledger.py`.
- **Q32, a split taxon called absent.** "Its species and genus aren't in GTDB" uses
  the header's sense of "in GTDB", a taxon GTDB has whole. But it reads as wrong where
  GTDB has the taxon split, as for *Pseudomonas* or *Serratia*: 725 decisions on the
  reference build say so of a genus GTDB splits, and 601 of such a species, of the
  4,357 that list absent ranks. Proposed: name those ranks apart, as in "GTDB splits
  its genus, Serratia, and its species and family aren't in GTDB; its order,
  Enterobacterales, is." This changes the decisions of AB000041 and AB000042 in
  `test_ledger.py`.

##### Decided (2026-12-06), the user

- **Q31:** (a). `in_tree` stays `yes`/`no`; the header's reading line says DuckDB reads
  it as a BOOLEAN, `yes` as true, and `n_alternatives` as a BIGINT, and the readback
  test compares the columns as typed.
- **Q32:** yes. A rank below a match whose taxon GTDB splits is named as split.

##### Deviations from the plan, besides those of "M16 red"

- **`ltp_correction_evidence`,** a new table: the ledger gives each correction's
  evidence, which `ltp_corrections` doesn't keep, and a test fixes that table's
  columns.
- **Shared helpers:** `sources.record_input`, `checksum` and `ROLES`;
  `invariants.headlines` and `violated`, so the header words the invariants as
  `miintax check` does.
- **An LTP release's csv** is downloaded once with `read_blob`, which also gives its
  size and SHA-256; it is written beside the cache, read into the parquet, and
  removed, so the checksum is of the bytes parsed.
- **`write_ledger`** writes to `<path>.part` and renames it into place, as the caches
  do.

##### Found, recorded for later

- **miint doesn't say which files it read.** For a GTDB directory, miintax picks the
  metadata files by miint's naming rule, and for a release it names the cached files
  by miint's cache layout (`<major>.<minor>/<prefix>_metadata_r<major>.tsv.gz`). A
  change to either in miint would be caught only by the tests. A miint function giving
  the files a source or release resolves to would remove the copy: a request for the
  miint team, if the user wants one.

##### Mutation checks

Each mutation below, applied alone, fails the tests named:
- `#` allowed in a field: the `#` case of
  `test_a_field_the_reader_would_misread_fails_the_write`;
- `load_tree` not recording the tree: `test_a_build_records_its_inputs_with_their_checksums`
  and `test_the_header_block_says_what_the_file_is`;
- an LTP release recording the parquet's path, not the csv's URL:
  `test_an_ltp_release_records_its_csvs_checksum`;
- NCBI's dump downloaded at every build: `test_a_days_dump_is_downloaded_once`;
- the genomes with only a domain left out: six tests in `test_ledger.py`,
  `test_build.py` and `test_cli.py`.

#### M16 refactor

*2026-12-06, on teedee.* Every test passes: 554 in the unit tier, in 12.0 s in
parallel, and the 22 parity tests.

- **Q31:** the header's reading line, and `test_the_file_reads_back_with_duckdb_row_for_row`,
  which now checks DuckDB's types (`in_tree` BOOLEAN, `n_alternatives` BIGINT, the
  rest text) and compares the rows as read, `yes` as true.
- **Q32:** the name match's sentence classifies each rank below the match (and, for an
  NCBI synonym, the match's own rank) by the record's own taxon: split, where
  `polyphyly` has it split, named; otherwise not in GTDB. "GTDB splits its genus,
  Ruminococcus, and its species and family aren't in GTDB; its order, Oscillospirales,
  is." With nothing absent, the match's clause says "is in GTDB". The approved
  changes: AB000041's and AB000042's decisions; a new test,
  `test_a_split_rank_is_named_as_split`, pins the form with only a split rank, on a
  new record of the split build, AB000022, off the tree. On the reference build,
  1,615 decisions now name a split rank.
- **Cleanups:** the split and absent lists come from small helpers (`_below`,
  `_split_taxa`, `_absent_ranks`); the unused Python `_english` is gone; the decision
  column's description says what "splits" means; the CLI's docstring and description
  name the ledger; `record_input` says a URL is read again for its checksum.
- **The reference build,** `builds/m16-refactor`: the two files are still byte for
  byte M15's; 921,627 rows. Timed alone, with `--database :memory:`
  (`builds/m16-retime`), `build()` took 10.4 s, `build_ledger` included, and
  `write_ledger` 3.1 s.
- **Left as it is, for the user:** a record of a split genus that the consensus parent
  reaches now reads "GTDB splits its genus, Serratia" twice, in the match's sentence
  and the consensus's. The consensus sentence could open "All the genomes of its
  genus are in …" instead; that would change the decisions of AB000041, AB000042 and
  AB000043.

#### M16 review

`/code-review medium` on `main..miintax` (`4f66fcf`, 2026-12-07) reported 8 findings,
4 of them important. Each was checked against the code; against miint's source
(`GtdbFiles.cpp`, `read_gtdb.cpp`) where it turns on what miint reads; by a test in
DuckDB where it turns on DuckDB's reading; and on the reference build
(`builds/m16-refactor`) where it bears on the outputs. Five are real (F1–F5), two
aren't as reported (F6, F7), and one is for later (F8). None of the fixes changes the
reference build's files or its ledger: its inputs are local files, its paths hold no
glob character, and no field holds a character the ledger refuses. No existing
expected value is to change for them.

The user approved the dispositions on 2026-12-07. F2 downloads with DuckDB (httpfs,
through `read_blob`, as `_download` does now), not another library, and miint reads
the local copy. The same day the user chose to reword the consensus sentence (under
"M16 refactor"). The wording proposed there, "All the genomes of its genus are in
…" for every consensus sentence, would lose information. Of the reference build's 198
consensus decisions, 27 name the split genus only in the consensus sentence, because
their first sentence is a placement at a higher split rank (AB365482: "GTDB splits
its class, Bacilli; …"). The proposal now waiting for the user: the short form only
where the match or placement sentence has already said that GTDB splits the genus
(171 on the reference build), and the long form otherwise (the 27). This changes the
expected decisions of AB000041, AB000042 and AB000043, which the user allowed.

**To fix:**
- **F1. A ledger that can't be written leaves the two files without one.**
  `write_ledger` refuses a field holding a tab, a line break, `#` or `"` only after
  `write_outputs` has written the two files. The build exits 1 and leaves
  `PREFIX.primary.tsv` and `PREFIX.secondary.tsv` without a ledger, and the next build
  refuses that `--output` because the files exist. Fix: the field check becomes its
  own function, which the CLI runs before writing the two files; `write_ledger` still
  runs it.
- **F2. A URL input's checksum is of a second download.** `record_input` reads a URL
  again, after the loader has read it. If the file changes between the two reads, the
  ledger records bytes the build didn't use, and a large GTDB file is downloaded
  twice. (M3 recorded the double read of a GTDB URL as a known limitation, before any
  checksum depended on it.) Fix: a context manager in `sources.py` yields a local
  path as it is. For a URL, it downloads the file once with `_download` into a
  temporary directory, keeping the URL's file name (miint tells a GTDB file's domain
  and compression from its name), and removes the directory when the load ends. The
  five loaders (a GTDB metadata file, LTP's csv, the tree, the taxdump, the
  corrections) read and checksum that copy, and record the URL. The release shortcuts
  are unchanged: they already read each file once, into the cache.
- **F3. A path with a glob character can name another file** (reported as a nit).
  DuckDB's readers take a glob, and try the path literally only when the glob matches
  nothing. Tested: when `out[1].primary.tsv` sits beside `out1.primary.tsv`,
  `read_blob`, `read_csv`, `read_text` and miint's `read_newick` all read
  `out1.primary.tsv`. So with `--output out[1]` and such a file beside it, the ledger
  silently records the other file's checksum. For an input, the loader and the
  checksum read the same wrong file, while the ledger records the path given; that
  reading has been wrong since M3. Fix: one helper escapes `[`, `*` and `?` as `[[]`,
  `[*]` and `[?]`, which DuckDB's glob reads as the character itself (tested). It is
  used wherever miintax gives DuckDB or miint a local path to read: `checksum`,
  `_gtdb_files`, LTP's csv and its cache, the corrections, the tree, the taxdump, and
  `miintax check`'s reading of the outputs. `checksum` also checks that the file it
  read is the one named. Review red tests each reader. A reader that doesn't glob,
  which miint's GTDB or taxdump readers may not, is left alone; its test shows which.
- **F4. Rank and tag names in new SQL:** `a.lin['genus']`, `a.lin['species']`,
  `', g__'` and `', s__'` in the `nearest_genome` column. Fix: take them from
  `miintax.constants`. The text is unchanged.
- **F5. A GTDB directory that gives no file would record no input.** `_gtdb_files`
  keeps the names that match miint's rule for a release's metadata files. This can't
  happen today: miint raises "no GTDB metadata file" for a directory without one, and
  its rule (`ParseReleaseFileName`, with `IsDigits`) accepts exactly what miintax's
  pattern does. But the rule is a copy, and if the two diverged the input would be
  dropped silently. Fix: a guard; `_gtdb_files` raises, naming the directory, when it
  gives no file.

**Not bugs:**
- **F6. "A release named differently fails after it has loaded"**
  (`_gtdb_release_files`). miint names every release's files the same way, in
  `ReleaseFileName` and `CachedPath`: `bac120_metadata_r<N>.tsv.gz` and
  `ar53_metadata_r<N>.tsv.gz`, under `<major>.<minor>`. So release 202 (`ar122`) or
  95 fails inside miint, with its hint that releases before 214.1 ship archives,
  before miintax records anything. If miint's layout changed, `checksum` would fail
  loudly ("names 0 files"). That miint doesn't say which files it read is already
  under "Found, recorded for later".
- **F7. "The name-match sentence vanishes when `_lacking_clause()` is NULL."** It is
  never NULL where it's used. For a match above species, each rank below it is either
  split or not (`EXISTS` is never NULL), so it goes to `m_split` or to `m_absent`. A
  synonym's list also includes its own rank. On the reference build, 1,863 of the
  20,282 exact and synonym matches have no match sentence, and each has a placement,
  a correction or a name-forms sentence in its place, in the decision's order.

**Later:**
- **F8. Two builds filling one cache entry at once can break each other.** The
  cache's temporary names are fixed: LTP's `<path>.part` since M3, and now
  `<path>.csv.part` and NCBI's `<path>.part`. Since the csv is removed afterwards, one
  build can delete the other's csv while it is being read. The cache has always
  assumed one writer at a time. Unique temporary names would fix this, but a failed
  run's `.part` would then stay behind instead of being overwritten by the next
  attempt.

**Review red (2026-12-07):** 7 new tests, each failing for its finding, and AB000041's
and AB000042's decisions in the consensus's short form. AB000043 keeps the long form,
since no sentence before its consensus says that GTDB splits Ruminococcus; its
docstring now says so.
- F1: `test_a_ledger_that_cannot_be_written_leaves_no_file` (`test_cli.py`). A
  correction's evidence holds `#`; today `out.primary.tsv` is left behind.
- F2: `test_inputs_given_as_urls_are_each_downloaded_once` (`test_build.py`). The
  five inputs are served on the loopback interface. Today the GETs per file are GTDB
  5, the taxdump 3, LTP, the tree and the corrections 2 each.
- F3: `test_input_paths_with_glob_characters_name_those_files`, GTDB as a file and
  as a directory (`test_build.py`); `test_a_prefix_with_glob_characters_records_its_own_files`
  (`test_ledger.py`); `test_check_reads_the_files_a_prefix_with_glob_characters_names`
  (`test_cli.py`). Each has a decoy `in1/` or `out1.*` beside `in[1]/` or `out[1]`.
  Today LTP's reader reads `in1/ltp.csv`, the ledger records `out1.primary.tsv`'s
  checksum, and `check` exits 2. miint's GTDB reader read the file as named, so it
  doesn't glob; green probes each of the others.
- F5: `test_a_gtdb_directory_without_a_metadata_file_named_raises` (`test_sources.py`),
  with miint's read stubbed. Today nothing is raised.
- The loopback server (`serve`) moved from `test_releases.py` to `conftest.py`, and
  now keeps each request's method and path.
- The other 552 unit tests pass. The parity tier is unaffected: no code changed.

**Review green (2026-12-07):** the fixes as listed, and the consensus's short form.
- F1: `check_ledger(con, prefix)` is the field check. The CLI runs it before
  `write_outputs`, and `write_ledger` still runs it.
- F2: `fetched(con, source)` in `sources.py`, used by `load_gtdb` (for a URL source),
  `load_ltp`, `load_ncbi` (for a given taxdump), `load_tree` and `correct_ltp`.
  `record_input` takes the copy, which it checksums in the URL's place. LTP's and the
  corrections' errors name the URL, not the copy. `_download` now logs "downloaded
  URL to PATH"; it said "cached", which is wrong for a temporary copy.
- F3: `glob_escape` and `path_literal` in `sql.py`. Every DuckDB reader miintax calls
  gets `path_literal`: `read_blob` (checksums, downloads), `read_csv` (LTP, `check`),
  `read_parquet` and `parquet_kv_metadata` (LTP's parquet and its cache), `read_json`
  (LTP's listing), `read_text` (the corrections), `glob` (a GTDB directory), and
  miint's `read_newick`, which globs (probed). miint's taxdump reader reads a path
  as named: an escaped path is "not found", and a decoy beside it isn't read. So it
  keeps `literal()`. `checksum` also checks that `read_blob` read the file named.
- **miint's GTDB reader, found by review red's test,** is a third case. It checks
  that a source exists as named (`FileExists`, `DirectoryExists`), then reads it with
  `read_csv(<path>)`, which globs (`read_gtdb.cpp`). So it read the decoy, for a file
  and for a directory, and an escaped path fails its check. A GTDB source whose path
  holds a glob character now reaches miint as a symbolic link named without one, in a
  temporary directory (`_unglobbed`). The bug is miint's: a REQUEST to duckdb-miint
  if the user wants one. Then `_unglobbed` can go.
- F4: the tags and ranks come from `miintax.constants`; the text is unchanged.
- F5: `_gtdb_files` raises, naming the directory.
- Consensus: the short form where the decision has no placement (`p_id IS NULL`) and
  `m_split` lists the record's genus; the long form otherwise.
- **Deviation:** red's two build tests iterated the connection, `con.execute(...)`
  without `fetchall()`, a TypeError. Fixed; no expected value changed.
- **Found, for the user:** with miint reading the decoy, a header and no rows, the
  build went on with no GTDB genome at all (`gtdb_raw` empty) and wrote a ledger of
  LTP records. Nothing fails a build whose GTDB source gives no genome. A guard
  would; no expected value would change.
- **Mutation checks,** each applied alone and caught by the test named: no
  `check_ledger` before writing (F1's); the tree read from the URL, not the copy (F2's);
  the GTDB path not linked (F3's build test, both cases); `checksum` unescaped (the
  prefix test); `check`'s reader unescaped (`check`'s test); no guard (F5's); the short
  form wherever there's no placement (AB000043); the short form never (AB000041).
- **Reference build** (`builds/m16-review`, 15.4 s for the whole CLI build): both
  files byte for byte `m16-refactor`'s. The ledger's 921,627 rows differ only in
  `decision`, in 171 rows, each exactly the short form; 27 consensus decisions keep
  the long form. The header block is the same but for the prefix, the time and the
  output files' names; every input's checksum is unchanged.
- **Tests:** every tier passes: 561 unit tests, in 13.2 s twice running (12 s at
  refactor; the 7 new tests add about a second), and the 22 parity tests.

**F9, decided by the user (2026-12-07).** A GTDB source that gives no genome fails
the build, naming it. The guard is per input (each `--gtdb-metadata`, or a release),
since GTDB's metadata files are never empty; a directory or release is one input.
The user declined a REQUEST to duckdb-miint for its GTDB path bug, so `_unglobbed`
stays.
- Red: `test_a_gtdb_source_that_gives_no_genome_raises` (`test_sources.py`): one
  file with a genome and one with only its header. Today nothing is raised. The other
  561 unit tests pass.
- Green: `_load_gtdb` numbers each input's rows (`gtdb_input`) as they are read,
  raises ValueError naming each input that gave none, and drops the column, so
  nothing is read twice. Every tier passes (562 unit tests, 22 parity). The
  reference build (`builds/m16-review2`) has the same files and ledger as
  `m16-review`, and the same `gtdb_raw`, columns and 901,341 rows. On a quiet
  machine the unit tier takes 13.3 s, twice running.

### M17: Overrides

*Status: done (2026-12-09); reviewed and approved. Plan: required, approved on
2026-12-09 with the one expected value it changes, `CODES` in `tests/test_ledger.py`.
Q33–Q36 were answered on 2026-12-09 (below), and the plan's Q37–Q39 the same day. The
code review's 8 findings, their dispositions and fixes are under "M17 review": the
user chose F4's scope and kept F3's rule, and no fix changed an expected value. The
measurements ran on teedee; the last reference build is `builds/m17-review-green`.
The phase commits are on `m17-phases-backup`.*

- **Goal:** curated lineages for tree tips that neither GTDB nor LTP names well,
  chloroplasts and mitochondria first, through one general mechanism with no special
  case for any clade. An override sets the lineage a tip has in the primary file, and
  stands only if the final taxonomy holds every invariant with it and the tree agrees
  with it.
- **Today:** the primary file holds only LTP records and GTDB genomes, and neither
  has organelles. So chloroplast and mitochondrion tips have no seed: tax2tree names
  them after whatever decorated node encloses them, and reads placed among them take
  that name. A neighbouring taxon's name can also spread over their clade, since a
  tip without a seed counts neither for nor against a node.
- **Decided (2026-12-09), the user:**
  - Q33, the mechanism: overrides, not organelle handling. The user: "they need to be
    valid w.r.t. the final taxonomy, eg 'cyanobacteriia' can't appear under many
    different phyla, but if represented as an override then it avoids special casing
    here."
  - Q34: an override may replace a lineage that GTDB or LTP gives. It states the
    lineage it replaces, so an override whose record has changed fails the build.
  - Q35: an override the tree contradicts fails the build (the check below).
  - Q36: an override introduces at most one new name, its deepest.
- **Out of scope:** the organelle lists themselves, which the user curates and which
  don't exist yet (2026-12-09); overrides of the secondary file; tax2tree.

#### M17 plan

##### The file

`miintax build --overrides FILE` (`build(..., overrides=None)`). There is no default:
an override names tips of one tree, so miintax ships none. Without the option the
build is M16's.

One JSON object per line, one line per tip (Q37), with exactly the keys `tip`,
`lineage`, `replaces` and `evidence`:

```
{"tip": "TIP1", "lineage": "d__Bacteria; p__Cyanobacteriota; c__Cyanobacteriia; o__Chloroplast", "replaces": null, "evidence": "…"}
{"tip": "G000000001", "lineage": "d__…; g__G; s__G e", "replaces": "d__…; g__G; s__G f", "evidence": "…"}
```

- `tip`: the id of a tree tip.
- `lineage`: in GG2's format, read with miint's `parse_lineage` as `miintax check`
  reads a line; the ranks below the deepest may be written empty (`f__`) or left out.
- `replaces`: the lineage the tip would otherwise have in the primary file, as the
  primary file would write it (Q39); null for a tip that would have none.
- `evidence`: why. It is written to the ledger, so it holds no tab, line break, `#` or
  `"`.

##### The checks

Each fails the build, naming the lines and tips; the reading checks run before the
passes, like the corrections', so a broken file fails at once.
1. **Well formed:** the keys; a lineage `parse_lineage` reads, with no gap and every
   name one tax2tree accepts (I6's rules); `replaces` null or such a lineage; a
   non-empty `tip` and `evidence`; no tip on two lines.
2. **Tips:** every tip is a tip of the tree.
3. **Stale** (Q34): a tip that would have a lineage in the primary file has exactly
   that lineage as `replaces`; a tip that wouldn't has null. An override equal to
   what it replaces fails too, since it overrides nothing.
4. **One new name** (Q36): every name above the deepest is in the taxonomy built
   without overrides (either file), under the same names above it. So a misspelt
   `c__Alphaproteobacterium`, or `c__Cyanobacteriia` under another phylum, fails
   here, naming the line, before the invariants see it.
5. **The tree** (Q35): for each new name, the clade of its tips (miint's `tree_lca`)
   holds no tip that has a lineage in the primary file, overrides included, without
   that name at its rank. Tips without a lineage, such as placed reads, don't count.
   So a set split over two clades with a genome between them fails, as does a clade
   that takes in an LTP type strain. An override into an existing taxon gets no tree
   check: that taxon's other tips are wherever tax2tree finds them.

Then the invariants are checked on the final tables, as now. Two lines giving one
new name different parents violate I1.

##### The build

- A module `miintax/overrides.py`: `read_overrides` (checks 1 and 2, after
  `load_tree`) and `apply_overrides` (checks 3 to 5, in `build_outputs` after the
  taxonomy tables are built and before `check_outputs`). Its tables, kept for
  inspection: `override_records(line, tip, lineage, replaces, evidence)`,
  `override_tips(id, line, lin, replaced)` and `override_clades(rank, name,
  lca_index, n_tips, intruders)`.
- `taxonomy_primary`: an overridden tip takes the override's lineage; a tip with no
  record is added. `taxonomy_secondary`: an overridden LTP record leaves it.
  `provenance`: method `override`.
- `build_inputs` records the file, role `overrides`, with its checksum.
- The ledger has a row for every overridden tip. Two new codes: `source` `tree`, a
  tip that is neither an LTP record nor a GTDB genome (Q38), and `method` `override`.
  The decision, from a fixed template: "An override (line N) gives it LINEAGE[,
  replacing LINEAGE]: EVIDENCE."
- `tree_lca` joins `MIINT_FUNCTIONS`, and R4's count of miint functions goes from
  eleven to twelve.
- The CLI's `build` takes `--overrides`, and fails, naming it, if it isn't a file.

##### Tests

Unit tests in `tests/test_overrides.py`, on small fixtures written in `tmp_path`:
- a tip with no record takes the override's lineage in the primary file, with method
  `override`, source `tree` and its ledger row;
- a GTDB genome and an LTP record, each with the right `replaces`, take the
  override's lineage, and the LTP record leaves the secondary file;
- each check fails, naming the line and tips: a malformed line; a tip not in the
  tree; a tip on two lines; `replaces` null where the tip has a lineage, different
  from it, set where it has none, or equal to `lineage`; a misspelt
  name above the deepest; a new name whose clade holds a genome; one new name on two
  clades with a genome between them; two lines giving one new name different
  parents (I1);
- tips without a lineage inside a new name's clade don't fail it;
- an empty overrides file gives the same tables as no file;
- `miintax build --overrides` with a missing file fails, naming it.

##### Expected values

Predicted, to be confirmed by running the unit and parity tiers in red: the one
expected value that changes is `CODES` in `tests/test_ledger.py`, which gains
`source` `tree` and `method` `override`. Nothing else changes without `--overrides`.
On the reference inputs, a build without overrides writes M16's two files byte for
byte, and its ledger differs only in the header lines for the two codes.

##### Exit

Every tier passes; the reference build as above. Once the user's organelle lists
exist, a reference build with them measures each set: one clade or not, any genome
or type strain inside, the taxa enclosing it, and what the build without the
overrides gives their tips. That measurement is not part of M17's exit.

##### Decided (2026-12-09), the user

- **Q37, the format:** one line per tip, not one entry per lineage with its tips.
- **Q38, the source of a tip with no record:** `tree`, since the tree is the only
  input that has it.
- **Q39, what `replaces` states:** the lineage the build would write without the
  override, not the input's. So a change to the passes, not only to GTDB or LTP,
  also fails an override of an LTP record, and its curator looks again.

#### M17 red

`tests/test_overrides.py` (32 tests) on a small build: a Bacillus clade (G000000001,
AB000001, AB000002), a Rickettsia genome (G000000002), a genome with only a domain
(G000000003), and three tips with no record (X1, X2, X3), which the overrides put in a
new `o__Mitochondria` under Alphaproteobacteria. In `tests/test_cli.py`, three for
`--overrides`: it applies the file, a missing file exits 2, a stale override exits 1
naming the tip. In `tests/test_ledger.py`, the approved change: `CODES` gains
`source` `tree` and `method` `override`.

Every new test fails for its intended reason: `build()` has no `overrides` argument
(TypeError), the CLI doesn't know `--overrides` (exit 2, and not the message the
missing-file test asks for), and the ledger's header lacks the two codes. The other
561 unit tests pass.

Settled by the tests, where the plan left it open:
- **The decision sentence:** "Written to the primary file by line N of the
  overrides file[, in place of LINEAGE]: EVIDENCE", the replaced lineage as the
  primary file writes it. An LTP record keeps its sentences up to the lines, which
  this replaces; a genome with only a domain keeps "GTDB gives it only a domain, so
  it isn't searched."; a genome in the tree has only this sentence.
- **`rank`** for an override is its lineage's deepest rank, in the ledger and in
  `provenance`; `n_alternatives` is empty.
- **`provenance`'s source** for a tip with no record is `tree`, as in the ledger.
- **The ledger's order:** LTP's records, GTDB's genomes, then the tips from the tree.
- **The errors** name the line and the tip: `line N: tip T: …`, or for a tip on two
  lines, `tip T is on lines 1 and 2`. The tree check names the new name and a tip
  that contradicts it.

Departure from the plan's prediction: the ledger's header also changes the
descriptions of `accession` (empty for a tip from the tree), `method` and `rank`
(which now cover overrides). They are read from `miintax/ledger.py`, so no expected
value changes for them, but a reference ledger's header differs in those lines too.

#### M17 green

`miintax/overrides.py`: `read_overrides` (after `load_tree`; without a file, an empty
`override_records`), `judge_overrides` (checks 3 and 4, on the taxonomy tables as the
build made them) and `check_override_clades` (check 5, after the overrides apply).
`output.build_outputs` applies them, takes overridden records out of the secondary
file and gives them method `override` in `provenance`. The ledger has the rows, codes
and sentences of the red phase. `miintax build --overrides`; `overrides` is an input
role.

Verified:
- Every tier passes: 619 tests, 597 unit and 22 parity. ruff passes.
- The reference build without overrides (`builds/m17-green`) writes
  `m16-review2`'s two files byte for byte. Its ledger's rows are the same; its
  header differs in the build, the time and the output names, the LTP source as
  given, the three column descriptions and the two codes.
- On the reference inputs, with overrides (in the scratchpad, not kept): a cherry of
  two read tips, and a clade of 1,396 read tips, as `o__Chloroplast` under
  Cyanobacteriia, are written, in builds of 9.9 s and 9.6 s; the two sets together
  fail the tree check, whose clade then holds 1,312 tips with a lineage.
- The unit tier takes 14.1–14.7 s on a quiet machine.

Deviations from the plan:
- **No `tree_lca`.** It takes pairs of tips; a name's clade is the deepest ancestor
  all its tips share, from `tree_ancestors`, which miintax already requires. So
  `MIINT_FUNCTIONS` and R4 are unchanged.
- **One more check:** a lineage whose species the primary file would write otherwise
  (in another genus, or with more than one word of epithet) fails, so an override's
  lineage is exactly its line.
- **Names tax2tree refuses** are mostly refused by `parse_lineage` itself (a second
  rank prefix); miint's `taxonomy_violations` on the overrides' lineages finds the
  gaps and any other such name. The strain is left out of that check, so a strain
  isn't reported as a gap above it too.
- **`build_outputs` needs `override_records`.** `tests/pass_inputs.py`'s
  `run_passes` reads no overrides after loading the tree, as `build()` does without
  a file. No expected value changes.
- **The ledger's description and rows lines** name the tips from the tree only when
  there are some, so a ledger without overrides keeps the header
  `tests/test_ledger.py` pins.
- **The three `--overrides` CLI tests moved** from `tests/test_cli.py` to
  `tests/test_overrides.py`, unchanged. `test_cli.py` is the unit tier's longest file
  (12.5 s serially), and a file's tests share a worker: with them, the tier took
  15.3–15.7 s, over its budget.
- **Long lists in errors** give five lines or tips and how many more.

Found, for later: when a new name's tips don't form a clade, the error names tips
that contradict the name, not which of the override's own tips lie outside its main
clade. With a large set split by a few outliers, the curator must find them. Once the
organelle lists exist, a report of the outliers may be worth adding.

#### M17 refactor

- `override_tips` and `override_clades` are each created once, with their final
  columns, from temporary tables: no columns dropped afterwards, no update.
- The stale checks are one `CASE` whose NULL means none, as the reading checks are.
- `lineage.TAG_LIST`, beside `RANK_LIST`, replaces the copies in `invariants.py` and
  `overrides.py`; `override_records` takes its struct type from `LINEAGE_TYPE`;
  `overrides.SOURCES`, unused, is gone.
- Lines the milestone added are within 88 columns.
- DESIGN.md's package layout and data model list `overrides.py` and the three
  tables; CLAUDE.md's data notes say what the overrides file is.

Every tier passes (619). The reference build without overrides again writes
`m16-review2`'s files byte for byte, and the ledger of `builds/m17-green`. The smoke
builds give the same results: the 1,396-tip clade in 10.1 s, and the split set fails
the tree check.

#### M17 review

`/code-review medium` on `main..miintax` (`ba2987d`, 2026-12-09) reported 8 findings,
4 of them important. Each was checked against the code, and F1–F4 by builds of
`tests/test_overrides.py`'s fixture. Five are real (F1, F2, F4, F6, F8), two aren't
as reported (F3, F5), and one is for later (F7). No fix changes an existing expected
value, nor a build without `--overrides`.

The user approved the dispositions on 2026-12-09, and chose F4's scope (every name new
to the primary file is checked against the tree) and F3's rule (a line that stops
above the name's rank contradicts it, as planned).

**To fix:**
- **F1. A lineage that names no taxon passes every check.** `parse_lineage` reads
  `d__`, or `d__; p__; c__`, as a struct with every rank NULL: no gap, no strain, and
  it survives `format_gg2`. The fixture's X1 with the lineage `d__` is written as
  `d__; p__; c__; o__; f__; g__; s__`, with a NULL rank in `provenance`, and no
  invariant objects. Fix: the reading checks refuse a lineage, or a `replaces`, that
  names no taxon.
- **F2. A lineage holding `#` or `"` passes the overrides' checks.** Only the evidence
  is checked for the characters the ledger can't hold, and miint's
  `taxonomy_violations` doesn't report them. Such an override (`p__Foo#1`) fails only
  at `check_ledger`, whose error names the tip but not the overrides file. (The
  finding also said a primary file may already have been written; it isn't: the CLI
  runs `check_ledger` before writing any file, since M16's F1.) Fix: the reading
  checks refuse those characters in the lineage and in `replaces`, naming the line.
- **F4. A name only the secondary file has gets no tree check.** `new_name` asks
  whether the deepest name is in either file. But the secondary file is tax2tree's
  `--secondary-taxonomy`, which only backfills tips: a name only it has has no seed,
  and the override makes the first. The fixture's `s__Bacillus novus`, which only
  AB000002's secondary line has, put on X1 and X2 in two clades with genomes between
  them, is written; `s__Bacillus foo` on the same tips fails the tree check. Fix
  (the user's choice): every name an override brings into the primary file, at any
  rank, is checked against the tree, so a parent only the secondary file has
  (`g__Fooella` above a new species) is checked too. An override still introduces
  at most one name new to both files, its deepest. `override_tips.new_name` becomes
  `new_ranks`, the ranks of the override's names that the primary file lacks.
- **F6. Five test docstrings cite DESIGN.md's markers** (Q34, Q35, Q36, Q39, "M16's")
  in `tests/test_overrides.py`. Fix: say the thing.
- **F8. `overrides.py` keeps a copy of the ledger's unwritable characters.** If the
  ledger's set grew, an override could pass its checks and fail at the end. Importing
  it from `ledger.py` would be circular (`ledger` imports `output`, which imports
  `overrides`). Fix: it moves to `constants.py`, which both import.

**Not bugs as reported:**
- **F3. "A tip whose line stops above the new name's rank contradicts it."** As
  planned: the clade must hold no tip with a lineage "without that name at its rank",
  and a line that stops above the rank lacks it. The fixture's AB000002, the type
  strain of Bacillus novus, whose primary line stops at `g__Bacillus`, inside the
  clade of a new `s__Bacillus foo` fails the build, and should: the curator looks at
  it. The user kept this rule. A test now pins it, and the docstrings say it.
- **F5. "One new name under two parents is checked as one clade."** tax2tree treats a
  name as one name whatever its parents, so the clade check groups by name. I1
  reports the homonym, as planned (`test_one_new_name_under_two_parents_violates_i1`).
  If the two tips lie in different clades, the clade check fails first, and its
  message is right.

**Later:**
- **F7. The CLI's `--overrides` refuses a URL that `build()` accepts.** As planned,
  and as `--ltp-corrections` does: both files are read through `fetched`, but the CLI
  checks both with `os.path.isfile`, for a usage error rather than a traceback.
  Accepting a URL in both would skip that check for a URL.

**Review red (2026-12-09):** 8 new tests in `tests/test_overrides.py`, 7 of them
failing for their finding; the other 598 unit tests pass.
- F1: `FAILURES` gains "a lineage that names no taxon" (`d__`, which builds today) and
  "a replaces that names no taxon" (today the stale check's "replaces must be null").
- F2: "a # in the lineage" and 'a " in the lineage' (both build today: `build()`
  doesn't run `check_ledger`), and "a # in replaces" (today the stale check's
  "replaces states …").
- F4: `test_a_name_only_the_secondary_file_has_is_checked_against_the_tree`
  (`s__Bacillus novus` on two clades) and
  `test_a_parent_only_the_secondary_file_has_is_checked_against_the_tree` (a new
  AB000003, *Fooella bar*, whose genus only the secondary file has, above a new
  species on each clade). Both build today.
- F3: `test_a_line_that_stops_above_a_new_names_rank_contradicts_it` pins the rule
  the user kept, and passes.
- `inputs()` takes an LTP list, and the "two clades" tree is the constant `SPLIT`. No
  expected value changes.
- The unit tier took 14.8 s, under a load average of 7.8.

**Review green (2026-12-09):** the fixes as listed.
- F1: the reading checks refuse a lineage or a `replaces` with no rank named ("names
  no taxon").
- F2: `_shape` checks the lineage, `replaces` and the evidence for the ledger's
  characters, naming the line.
- F4: `judge_overrides`'s `_known` records whether the primary file has each prefix,
  and `override_tips.new_ranks` lists the ranks, domain down, whose names the primary
  file lacks under the same names above. `check_override_clades` checks a clade for
  each name at each of those ranks. The rule against coining a name above the deepest
  still reads both files.
- F6: the five docstrings say what the markers stood for. F3: the module's and
  `check_override_clades`'s docstrings say that a line stopping above the rank lacks
  the name.
- F8: `constants.LEDGER_UNWRITABLE`, which `ledger.py` and `overrides.py` import.
- DESIGN.md's data model gives `override_tips` and `override_clades` as they now are.

Verified:
- Every tier passes: 627 tests, 605 unit and 22 parity. ruff passes.
- The reference build without overrides (`builds/m17-review-green`) writes
  `m17-green`'s two files byte for byte, and the same ledger rows; the header differs
  in the build, the time, the output names and the LTP source as given.
- A smoke build on the reference inputs with a clade of 1,748 read tips as
  `o__Chloroplast` under Cyanobacteriia (from `tree_ancestors`, in the scratchpad, not
  kept) writes them all, one name new to the primary file. Under a load average of 6,
  it took 13.3 s, and the same build without the overrides 13.2 s.
- The unit tier took 14.3–14.4 s, under a load average of 6.7.

## 7. Making Claude effective

- CLAUDE.md covers:
  - purpose and output contract;
  - commands (env, test tiers, build);
  - the rules in §2.3;
  - the milestone process;
  - where reference data lives;
  - a pointer to the defect registry.
- The fast unit tier gives quick feedback, and test intent is written down.
- Intermediate tables in the database file can be inspected in the DuckDB shell.
- Provenance explains any record.
- This document is the source of truth and is updated in each milestone's commit.

## 8. Risks

| ID | Risk | Mitigation |
|----|------|------------|
| R1 | The DuckDB and miint versions must match. | Version-checked loading (§4.2); pinned `duckdb`. |
| R2 | Regex and Unicode behave differently in polars (Rust) and DuckDB (RE2). | Component parity on the full real inputs from M2 onward. |
| R3 | pltax's arbitrary choices limit what parity can check. | The unstable set, `n_alternatives`, and the rule *U* ⊆ *A*. |
| R4 | miint's functions change while tax2tree is being built. | miintax uses eleven miint functions (§4.1), and `connect()` fails, naming them, if any is missing. It requires a miint release no older than `MIINT_MINIMUM` (Q14, M14). |
| R5 | The faithful port keeps the defects through M6. | Accepted; the defect registry tracks them. |
| R6 | Performance of the tree pass (662,539 nodes, 7 ranks). | miint's `tree_nearest_tip` searches once for every LTP tip, in 0.08 s; the whole pass took 0.7 s in M5b's prototype. |
| R7 | Reference inputs live outside git. | The manifest has sha256 sums, and the parity tiers verify them first. |

## 9. Open questions

| Q | Milestone | Question |
|---|-----------|----------|
| Q1 | process | **Decided:** Claude runs `/code-review`, then the user reviews (§2.1). |
| Q2 | M0 | **Decided:** yes, dump pltax's intermediate tables (§6, M0). |
| Q3 | M1 | **Decided:** `ruff format` and `ruff check`. |
| Q4 | M1 | **Decided:** Python 3.12 or later. |
| Q5 | M3 | **Decided:** explicit paths, plus release shortcuts that download once into a cache. Tests mock the network (M3 plan). |
| Q6 | M3 | **Decided:** Newick only. |
| Q7 | M6 | **Decided (2026-11-10):** GG2's `d__X; p__Y`, the string the TSVs carry (`format_gg2`). |
| Q8 | M6 | **Decided (2026-11-10):** no parquet. `miintax build` writes the two TSVs and keeps the database, by default `<prefix>.duckdb`; `--database :memory:` keeps nothing. |
| Q9 | M6/M14 | **Decided (2026-11-10):** keep the internal base-plus-suffix struct through M7. **Extended in M7's review (2026-11-12):** keep it until M14, which moves lineage parsing and formatting into miint and decides the representation. **Decided (2026-11-18):** miint's shared lineage schema, names whole; base and suffix from `gtdb_label` and `gtdb_species_label` (M14). |
| Q10 | M8 | **Decided (2026-11-12):** fail on any violation. No TSV is written and the build exits 1; the database keeps `invariant_violations`. `--allow-violations` writes the files anyway, for measurement only (§4.5). |
| Q11 | M9 | **Decided (2026-11-13): type strains first,** as proposed below. After M9's prototype (§3.6), the user chose: type strains of species, scientific names first; their shared ranks; the name-and-tree lineage where it agrees and is deeper; rule 2; the tree otherwise only checked. D3 and D16 for records without a type genome move to M11 (M9's Part 1 result). Policy for ambiguous matches: reject and fall through, choose by the tree, or take what the alternatives have in common? **Proposal (2026-11-05, from §3.4):** where the record's type strain has a genome in GTDB (84% of LTP 10_2024), take GTDB's lineage for it, keeping only the ranks its type-strain genomes agree on; otherwise an exact species match; otherwise the tree; genus-level names and synonyms last, if at all. Where candidates disagree, keep only the ranks they share. This changes the main evidence, not only how ties are broken, so M9 may need to be split. It needs `gtdb_type_designation_ncbi_taxa` and `ncbi_species_taxid` from the GTDB metadata, which `gtdb_raw` doesn't keep. |
| Q12 | M10 | **Decided (2026-11-13):** `qc_failed` is dropped: miintax no longer reads it. A GTDB record with only a domain, from any input, is neither written to the primary file nor used as a nearest genome (M10's plan). Policy for `qc_failed`, and whether to keep GTDB records that have only a domain? |
| Q13 | M12 | **Decided in M5b:** the smallest enclosing clade, which is pltax's principle. The choice hardly changes accuracy (§3.5); the clade follows shared ancestry, not branch lengths. |
| Q14 | M14 | **Decided (2026-11-18):** a minimum release, v1.1.0, checked by `connect()` and recorded by each build; installed from microbio.me's tagged release builds until the community repository serves it (M14). Pin a miint version (community release or local build)? |
| Q15 | process | **Decided:** merge after M7, then after each reviewed milestone. |
| Q16 | process | **Decided:** commit each phase, then squash into one milestone commit after review. |
| Q17 | M3 | **Decided:** a one-off check. The raw r232 TSVs go in `../gtdb-r232/` and are compared with the caches once; the result is recorded in M3. |
| Q18 | M5b | **Decided (2026-11-10):** "pltax is not necessarily correct": do what is most correct and justifiable. After the prototype (§3.5), the user chose agreement: a record takes its nearest GTDB genome's lineage only at a rank where that genome carries the record's own label. M12 folds into M5b. |
| Q19 | M15 | **Decided (2026-12-03):** by the rule least likely to upset biologists who know the organisms (the user's criterion). A genus-level match the tree contradicts is cut to the deepest rank the match and the tree agree on, and miintax never takes a genus from the tree alone (M15, "Decided"). |
| Q20 | M15 | **Decided (2026-12-03):** by the same criterion, a genus-level synonym is used only where the tree agrees, and of several, only the one it agrees with. |
| Q21 | M15 | **Decided (2026-12-03):** the secondary file stays, with species: it is tax2tree's `--secondary-taxonomy`, which backfills a tip's ranks below what its decoration reaches. Whether M15 changes its rule depends on the measurements on M14's output. |
| Q22 | M15 | **Decided (2026-12-03):** the reference inputs are copied to teedee, so M15's prototypes run there. |
| Q23 | M16 | **Decided (2026-12-04):** the ledger is a TSV that describes itself, with no Frictionless `datapackage.json` beside it. |
| Q24 | M16 | **Decided (2026-12-04):** a row per record: its final lineage and every decision on it. |
| Q25 | M16 | **Decided (2026-12-04):** every record, LTP's and GTDB's genomes alike, with the inputs' versions and checksums. |
| Q26 | M16 | **Decided (2026-12-04):** gzipped, `<prefix>.ledger.tsv.gz`. |
| Q27 | M16 | **Decided (2026-12-04):** with no `--taxdump`, NCBI's current dump is downloaded into miintax's cache, dated, so it has a checksum. |
| Q28 | M16 | **Decided (2026-12-04):** `build()` ends with the `ledger` table; the CLI writes it with `write_ledger`, only beside the two files. |
| Q29 | M16 | **Decided (2026-12-04):** genomes with only a domain have rows, saying they are neither written nor searched. |
| Q30 | M16 | **Decided (2026-12-04):** an LTP release cached without its csv's checksum is refused, naming the file. |
| Q31 | M16 | **Decided (2026-12-06):** `in_tree` stays `yes`/`no`; the header says DuckDB reads it as a BOOLEAN and `n_alternatives` as a BIGINT. |
| Q32 | M16 | **Decided (2026-12-06):** a rank below a match whose taxon GTDB splits is named as split. |
| Q33 | M17 | **Decided (2026-12-09):** curated lineages, chloroplasts and mitochondria first, come through general overrides, with no special case for any clade. |
| Q34 | M17 | **Decided (2026-12-09):** an override may replace a lineage from GTDB or LTP, stating the lineage it replaces. |
| Q35 | M17 | **Decided (2026-12-09):** an override the tree contradicts fails the build. |
| Q36 | M17 | **Decided (2026-12-09):** an override introduces at most one new name, its deepest. |
| Q37 | M17 | **Decided (2026-12-09):** the overrides file has one line per tip. |
| Q38 | M17 | **Decided (2026-12-09):** a tip with no LTP or GTDB record has `source` `tree` in the ledger. |
| Q39 | M17 | **Decided (2026-12-09):** `replaces` states the lineage the build would write without the override, not the input's. |

## Appendix A: pltax semantics (the specification for M2–M6)

### A.1 Parsing a lineage (`lineage_to_struct`)

For rank *i* (domain = 1 … species = 7):

1. Take field *i* of the lineage split on `;`. It is NULL if the lineage has fewer fields.
2. Strip Unicode `White_Space` from both ends. This is what Rust's `str::trim` removes,
   which is what polars' `strip_chars()` calls.
3. **Remove the tag** (`d__`, `p__`, …, `s__`):
   - NULL stays NULL;
   - a value that doesn't start with the tag is left unchanged;
   - a value longer than the tag loses the tag;
   - a value equal to the tag becomes NULL.
4. **Extract the base and suffix.**
   - **Ranks other than species** use `^([a-zA-Z0-9-]+)(_[A-Z0-9_]+)?$`. The base is
     group 1 and the suffix is group 2 without its leading `_`.
   - **Species** uses `^([a-zA-Z0-9-]+)(_[A-Z0-9_]+)? ([a-zA-Z0-9 .-]+)(_[A-Z0-9_]+)?$`.
     The base is group 3, the epithet, which may contain spaces (`subsp.`). The suffix is
     group 4. The genus written inside the species string is discarded.
   - Leftmost-first matching, so `foo bar baz_A_1` gives the epithet `bar baz` and suffix
     `A_1`.
   - No match, or a group that doesn't take part in the match, gives NULL.
   - In DuckDB, `regexp_extract` returns `''` in those cases. Every group that can match
     is non-empty, so `nullif(…, '')` is exact.

### A.2 Formatting (`struct_to_lineage`)

- **Ranks other than species:** `tag + base`, plus `'_' + suffix` when the suffix is set.
  NULLs are skipped, so a NULL base gives the bare tag.
- **Species:** `s__ + genus base [+ '_' + genus suffix] + ' ' + first token of epithet
  [+ '_' + species suffix]`.
  - If the epithet is NULL, the result is just `s__`.
  - If the genus is NULL but the epithet is set, the result is `s__ epithet`.
  - The genus part always comes from the genus rank, which is how it gets corrected.
- The seven parts are joined with `'; '`.
- **Bare names for the miint schema:** the part after the tag, with `''` turned into NULL.
  This can be reversed exactly as `tag + coalesce(bare, '')`.

### A.3 Exact pass

- **Taxon value** at a rank: the base label. At species it is
  `genus_base || ' ' || first token of the epithet`, which is NULL if either part is NULL.
- **Polyphyletic taxa** at a rank: for every GTDB row, group by the label; the label is
  polyphyletic if any row has a suffix. At species the label is
  `genus_base || ' ' || epithet`, using the full epithet, and the suffix considered is the
  species suffix only.
  - The taxon value uses only the epithet's first token, so a species whose epithet has
    a space (`sA subsp. x_B`) is polyphyletic under one key but matched under another, and
    its suffix doesn't exclude it. GTDB epithets have no spaces (none in r232), so this
    can't happen with GTDB data. The port keeps it.
- **Monophyletic candidates** at a rank: GTDB rows (bac120, ar53 and qc_failed, whether
  or not they are in the tree) whose taxon value is not polyphyletic. pltax keeps an
  arbitrary row for each taxon value. The port keeps every distinct lineage after cutting
  below the rank (`monophyletic`), and counts them as `n_alternatives`.
- **Exact match:** the LTP taxon value equals a monophyletic taxon value. The record gets
  that GTDB lineage with every rank below the matched rank (and its suffix) set to NULL.
- **Synonym match**, tried only when there is no exact match at the rank:
  1. Find NCBI taxa whose node rank equals the rank name literally and which have any
     name, of any class, equal to the LTP taxon value.
  2. Take every name of those taxa at that rank. The port leaves out the record's own
     name: it can only find the exact match again, which pltax had already ruled out.
  3. Keep the names that equal a monophyletic taxon value.

  pltax takes an arbitrary match. The port takes the one whose GG2 string sorts first,
  then the smallest struct, and records `n_alternatives`. This rule also applies to
  several exact matches.
- **Why a set-based version gives the same result.** pltax loops from species up to
  domain. A record takes part at a rank only if it hasn't matched yet, which pltax checks
  as "domain is NULL". A record's candidates at a rank depend only on its own taxon value
  and on the GTDB and NCBI tables, not on other records. So the result is: assign the most
  specific rank that has a candidate, preferring exact over synonym at that rank.

  The only exception would be a matched GTDB lineage with a NULL domain, which pltax would
  treat as still unmatched. M4 asserts that every GTDB lineage has a domain.

### A.4 Polyphyletic pass

This is pltax's behavior. miintax deliberately differs (M5b, §3.5). It searches every GTDB
genome once, and it places a record only where its nearest genome carries the record's
own label. A synonym match above species doesn't resolve its own rank.

Starting from the state after the exact pass, `resolved = ∅`. For each rank from species
up to domain:

1. Add to `resolved` every record whose lineage after the exact pass has this rank set.
2. **Candidates** are the LTP records not in `resolved` whose taxon value equals a
   polyphyletic GTDB label at this rank that is carried by at least one GTDB genome that
   is a tree tip.
3. **Targets** are every such GTDB tip, across all candidate labels (D4).
4. **Selecting a target.** Bottom-up over the tree, a tip that is a target selects itself
   at distance 0.
   - An internal node selects from the child whose own selected distance is smallest,
     ignoring the edge to that child (D5). Ties go to the first child in Newick order.
   - The node's distance is that child's distance plus the child's edge length.
5. **Matching.** For each candidate that is a tree tip, walk up its ancestors starting
   from its parent. The first ancestor that has a selected target supplies it.
   - Accept the match only if that target's GTDB taxon value at this rank equals the
     candidate's LTP taxon value.
   - An accepted record gets the target's GTDB lineage cut below this rank and is added
     to `resolved`.
6. **Order matters.** The targets depend on which records are still unresolved, so ranks
   must be processed in order.
7. If a target accession has more than one GTDB row (D12), pltax would duplicate the
   record. The port takes the smallest lineage and records `n_alternatives`.

The final LTP lineage is the polyphyletic match if there is one, otherwise the exact or
synonym match, otherwise all NULL.

### A.5 Sources

- **GTDB:**
  - Rows are `qc_failed` ∪ ar53 ∪ bac120, with column names lowercased and spaces replaced
    by underscores.
  - In `qc_failed` the first `Actinomycetia` becomes `Actinomycetes`.
  - `id = 'G' + the nine digits` matched by `_([0-9]{9})\.` in the accession, or NULL if
    there is no match.
  - The lineage is parsed from `gtdb_taxonomy`.
- **LTP:**
  - The file is tab-separated with no header, in cp1252, with columns accession, species,
    lineage.
  - In the lineage, the first ` Bacteria` becomes `Bacteria`, then
    `lineage = lineage || ';' || species`, which is NULL if either is NULL.
  - Corrections, in order:
    1. replace the first `Bdellovibrionota;Bdellovibrionota` with `Bdellovibrionota`
       (AJ288899);
    2. replace the first `Actinomycetota;;Thermoleophilia` with
       `Actinomycetota;Thermoleophilia` (HQ223108);
    3. set the KF303137 lineage to
       `Bacteria;Bacteroidota;Flavobacteriia;Flavobacteriales;Flavobacteriaceae;Aestuariibaculum`,
       which drops its species (D6).
  - `id = accession`.
- **NCBI:** names of every class, joined to their node's rank.

### A.6 Outputs

- **Primary:**
  - LTP records with their final lineage, all NULL if unassigned, which formats as
    `d__; p__; c__; o__; f__; g__; s__`;
  - plus GTDB records with their own lineage, one line per GTDB row (D12);
  - restricted to ids that are tree tips;
  - formatted per A.2 and sorted.
- **Secondary:**
  1. Take LTP records whose final lineage has any NULL rank; an unassigned record has
     all of them NULL.
  2. Fill those ranks with the base names from LTP's own lineage. Suffixes are not filled,
     so they stay NULL at filled ranks, even where LTP's lineage has one.
  3. Keep a record only if all seven ranks are then set.
  4. Restrict to tree tips, format and sort.
- **Files:** polars' `write_csv` with a tab separator and no header: `id<TAB>lineage`
  lines, a final newline, sorted by lineage only, so tied lineages come in an arbitrary
  order (D10). polars would quote a field holding a tab, a line break or a `"`; none
  occurs in the reference output.
- **miintax (M6):** the same lines, sorted by lineage and then id. A field polars would
  quote raises instead, naming the ids, since tax2tree doesn't unquote.
- **miintax (M8):** a GTDB id on several rows is refused (D12), so a genome has one
  primary line. No file is written while the outputs violate an invariant, unless
  `--allow-violations` is given (§4.5).

## Appendix B: The pltax reference runs

See `../miintax-parity/manifest.json`.

- **Inputs:** GTDB r232 (pltax parquet caches), LTP 10_2024, the NCBI taxdump from
  2024-09-13, and the 2026.04.01 placement tree.
- **Output:** 29,625 primary and 4,897 secondary lines per run.
- **Instability:** 228 primary and 227 secondary ids differ between the two runs.
- **Cost:** 56–76 s and 4.2–4.5 GB of memory per run.

## Appendix C: Glossary

- **Base label:** a label without its GTDB suffix. `Bacillota` is the base of
  `Bacillota_A`.
- **Suffix** (pltax: *polylabel*): GTDB's marker for one part of a split taxon, such as
  `A` in `Bacillota_A`.
- **Polyphyletic label:** a base label that GTDB uses with at least one suffix at that
  rank.
- **Taxon value:** the string compared when matching at a rank. It is the base label,
  except at species, where it is the genus base plus the first token of the epithet.
- **Cutting below a rank** (pltax: *scrub*): setting every more specific rank and its
  suffix to NULL.
- **Primary and secondary:** the two taxonomy files that both go to tax2tree (§3.2).
- **G-accession:** a Web of Life genome id, `G` plus nine digits.
- **n_alternatives:** the number of distinct lineages a choice was made from. Above 1
  means the choice was ambiguous.
