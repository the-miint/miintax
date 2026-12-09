"""The ledger: one row per record a build read, every LTP record and every GTDB genome,
and per tip of the tree an override gives a lineage, with its lineage in the two files
and what was decided about it and why.

build_ledger creates the table ledger from the build's tables, one row per record, LTP's
records first, then GTDB's genomes, then the tips no input has a record of, each in id
order. Its decision column says, in
sentences, what the build did to the record, in the order it decides: the correction
applied to LTP's record; the two forms of its name, where its binomial names another
genus than its lineage; its placement by the tree in a piece of a split label, or else
its name match and the tree's check of it; the consensus parent; its type strain; and
the lines written, or else the override that gives its line. The other columns give the
evidence, with exact accessions.

write_ledger writes it to <prefix>.ledger.tsv.gz, gzipped and tab-separated, after a
header block of lines starting '# ' that make the file self-describing: what it is, the
build, the software, every input with its source and SHA-256, the two files written
with it and their SHA-256, the invariants, the rows, and what each column and each
code means. It needs the two files, so it can't be written without them.
"""

import datetime
import logging
import os

from miintax.constants import (
    GENUS,
    LEDGER_UNWRITABLE,
    RANKS,
    SCIENTIFIC,
    SPECIES,
    TAGS,
)
from miintax.invariants import counted, headlines, violated
from miintax.lineage import at_rank, field, remove_tag, taxon_value
from miintax.output import FILES
from miintax.sources import ROLES, checksum, g_accession
from miintax.sql import identifier, literal, sample

log = logging.getLogger(__name__)

# Each column, in order: its name, what it holds, and what an empty field means.
COLUMNS = (
    (
        "id",
        "the record's id, as the tree names its tip: an LTP record's accession, a "
        "GTDB genome's G and its assembly's nine digits.",
        "only for a GTDB genome whose accession has no nine-digit number.",
    ),
    ("source", "where the record comes from (see its values below).", "never."),
    (
        "accession",
        "an LTP record's 16S sequence accession, its id; a GTDB genome's assembly "
        "accession, as GTDB writes it, RS_GCF_ or GB_GCA_ and the assembly.",
        "for a tip from the tree, which no input has a record of.",
    ),
    (
        "name",
        "the species as the input writes it: LTP's, before any correction, or GTDB's.",
        "when the input names no species, and for a tip from the tree.",
    ),
    (
        "input_lineage",
        "the lineage as the input writes it: LTP's, before any correction and without "
        "the species, or GTDB's taxonomy string.",
        "when LTP gives none, and for a tip from the tree.",
    ),
    (
        "in_tree",
        "whether the record is a tip of the tree (see its values below); only tips are "
        "written.",
        "never.",
    ),
    (
        "primary",
        "the record's line in the primary file, as written.",
        "when it has none: it isn't a tip, or it is a GTDB genome with only a domain.",
    ),
    (
        "secondary",
        "the record's line in the secondary file, as written: its primary line "
        "completed to species from LTP.",
        "when it has none.",
    ),
    (
        "method",
        "how the record got its lineage (see its values below): an LTP record, by "
        "a pass; any tip, by an override.",
        "for a GTDB genome without an override, and for an LTP record without a "
        "lineage.",
    ),
    (
        "rank",
        "the rank the method assigned the record to; for an override, its "
        "lineage's deepest.",
        "as for method.",
    ),
    (
        "n_alternatives",
        "how many lineages the method chose among; for a type strain, how many "
        "distinct lineages its type genomes have.",
        "as for method, and for an override.",
    ),
    (
        "decision",
        "what was decided about the record, and why, in sentences, in the order the "
        "build decides. A taxon in GTDB is one GTDB has whole; one GTDB has only in "
        "pieces with suffixes, as Bacillus_A and Bacillus_B, it splits.",
        "never.",
    ),
    (
        "correction",
        "the correction applied to LTP's record: its kind, LTP's value → the corrected "
        "one, and the evidence for it.",
        "when none was applied.",
    ),
    (
        "name_forms",
        "for an LTP record whose binomial names another genus than its lineage, each "
        "form of its name: written, the binomial as written, and lineage, its epithet "
        "under the lineage's genus; each with NCBI's status of it, and which is "
        "current.",
        "for any other record.",
    ),
    (
        "ncbi_taxa",
        "the NCBI species taxa the LTP record's name finds: the taxid, the name, and "
        "the name's class.",
        "when its name finds none.",
    ),
    (
        "type_genomes",
        "the accessions of the LTP record's type genomes: the GTDB genomes of its type "
        "strain, linked through its NCBI taxa.",
        "when GTDB has none.",
    ),
    (
        "type_strain",
        "whether its type genomes' lineage was used (see its values below), and the "
        "most general rank where its nearest genome in the tree conflicts with them.",
        "when it has no type genome.",
    ),
    (
        "name_match",
        "the match of the LTP record's names to GTDB: the method, the rank and GTDB's "
        "taxon, and where several lineages matched, how many.",
        "when nothing matched.",
    ),
    (
        "nearest_genome",
        "the LTP record's nearest GTDB genome in the tree, in the smallest clade "
        "around it that holds one: its accession, genus and species, the distance, "
        "and how many more genomes are as near.",
        "when the record isn't a tip.",
    ),
    (
        "placement",
        "where the tree placed the LTP record in a piece of a label GTDB splits: the "
        "rank, the piece, the genome it was placed beside, and where its clade holds "
        "several pieces, how many.",
        "when the tree placed it nowhere.",
    ),
    (
        "checks",
        "each check of a genus or species matched by name against the record's nearest "
        "genome: the taxon, the outcome (see its values below), and the rank the record "
        "kept.",
        "when none was made.",
    ),
    (
        "consensus",
        "what the consensus parent did to a record of a genus GTDB splits (see its "
        "values below), and the consensus: the rank and label every genome of the genus "
        "shares.",
        "when it changed nothing, or didn't apply.",
    ),
    (
        "secondary_name",
        "where the species of a tip's secondary line comes from (see its values "
        "below), and the name.",
        "when its primary line has a species, or it isn't a tip.",
    ),
    (
        "used_by",
        "for a GTDB genome, the LTP records it is a type genome of, and those it is the "
        "nearest genome of.",
        "for an LTP record, and for a genome no record uses.",
    ),
)
NAMES = tuple(name for name, _, _ in COLUMNS)

# Each value of the coded columns, and what it means.
CODES = (
    ("source", "LTP", "an LTP record."),
    ("source", "GTDB", "a GTDB genome."),
    (
        "source",
        "tree",
        "a tip of the tree that is neither an LTP record nor a GTDB genome, which an "
        "override gives a lineage.",
    ),
    ("in_tree", "yes", "a tip of the tree."),
    ("in_tree", "no", "not a tip of the tree, so written to neither file."),
    ("method", "type_strain", "the lineage its type genomes share."),
    (
        "method",
        "exact",
        "GTDB's lineage for its name, at the most specific rank GTDB has whole.",
    ),
    ("method", "ncbi_synonym", "GTDB's lineage for another NCBI name of its taxon."),
    (
        "method",
        "phylogenetic",
        "the lineage of its nearest genome in the tree, which carries a piece of its "
        "split label.",
    ),
    ("method", "consensus", "the ranks every GTDB genome of its split genus shares."),
    (
        "method",
        "override",
        "the lineage a line of the overrides file gives it, in place of any other; an "
        "overridden LTP record has no secondary line.",
    ),
    ("type_strain", "used", "the record takes its type genomes' lineage."),
    (
        "type_strain",
        "name_deeper",
        "its name agrees with its type genomes and goes deeper, so it keeps its name's "
        "lineage.",
    ),
    (
        "type_strain",
        "contradicted",
        "its name and its nearest genome agree, at order or above, against its type "
        "genomes, so it keeps its name's lineage.",
    ),
    (
        "type_strain",
        "no_shared_rank",
        "its type genomes share no rank, so they aren't used.",
    ),
    ("checks", "agrees", "the nearest genome carries the taxon, which stands."),
    (
        "checks",
        "chosen",
        "the nearest genome carries one of the record's candidates, which it takes.",
    ),
    (
        "checks",
        "cut",
        "the nearest genome carries another taxon, so the record keeps only the ranks "
        "they share.",
    ),
    (
        "checks",
        "tied",
        "other genomes are as near, so the tree says nothing of the taxon.",
    ),
    (
        "checks",
        "no genus",
        "the nearest genome has no genus, so the tree says nothing of it.",
    ),
    (
        "checks",
        "no species",
        "the nearest genome has no species, so the tree says nothing of it.",
    ),
    (
        "consensus",
        "extended",
        "the record's lineage agrees with the consensus, which goes deeper, so it "
        "takes the consensus.",
    ),
    (
        "consensus",
        "replaced",
        "the record's name match conflicts with the consensus, which replaces it.",
    ),
    (
        "consensus",
        "placement kept",
        "the record's placement conflicts with the consensus, and stands.",
    ),
    (
        "consensus",
        "cut kept",
        "what a check cut the record to conflicts with the consensus, and stands.",
    ),
    ("secondary_name", "LTP", "LTP's binomial, whose genus is the line's."),
    (
        "secondary_name",
        "GTDB",
        "the one species GTDB names in the line's genus with the record's epithet.",
    ),
    (
        "secondary_name",
        "NCBI",
        "NCBI's scientific name, or else a synonym, for the record's taxon in the "
        "line's genus.",
    ),
    (
        "secondary_name",
        "none",
        "no species is published for the record in the line's genus, so it has no "
        "secondary line.",
    ),
)

DESCRIPTION = (
    "# miintax ledger: one row per LTP record and GTDB genome a build read, with its "
    "lineage in the build's output files and what was decided about it, and why."
)
# The description of a ledger with rows for tips no input has a record of.
_WITH_TREE = (
    "# miintax ledger: one row per LTP record and GTDB genome a build read, and per "
    "tip of the tree an override gives a lineage, with its lineage in the build's "
    "output files and what was decided about it, and why."
)
FORMAT = (
    "# format: UTF-8, tab-separated, gzipped: these lines, each starting with '# ', "
    "then a header row, then one row per record.",
    "# fields: a field holding several values separates them with '; '; an empty "
    "field means the column doesn't apply to the record, as each column's line says.",
    "# reading: zcat FILE, or in DuckDB, read_csv(FILE, delim = '\\t', "
    "comment = '#', header = true), which reads in_tree as a BOOLEAN, yes as true, "
    "and n_alternatives as a BIGINT.",
)
VIOLATED = (
    "# invariants: violated; the output files were written with --allow-violations, "
    "for measuring a build, never for a release"
)

# The most specific rank of the record's final lineage, lin.
_DEEPEST = (
    "CASE "
    + " ".join(
        f"WHEN lin[{literal(r)}] IS NOT NULL THEN {literal(r)}" for r in RANKS[::-1]
    )
    + " END"
)


# The sentences below are SQL on the columns of _ltp_rows' joined.


def _correction_sentence():
    """The correction applied to LTP's record."""
    return """CASE kind
        WHEN 'spelling' THEN 'LTP''s ' || original || ' is corrected to ' || corrected
            || '.'
        WHEN 'renaming' THEN 'LTP''s ' || original || ' is renamed ' || corrected || '.'
        WHEN 'lineage' THEN 'LTP''s lineage ' || original || ' is corrected to '
            || corrected || '.' END"""


def _forms_sentence():
    """The two forms of the record's name: which it follows, and why."""
    return """CASE WHEN followed
        THEN 'LTP files it under ' || l_genus || '; its name as written, ' || w_name
            || ', is NCBI''s scientific name, so it takes ' || w_genus || '.'
        ELSE 'LTP files it under ' || l_genus || ' but writes it ' || w_name || '; '
            || CASE WHEN l_status = 'scientific name'
                    THEN l_name || ' is NCBI''s scientific name'
                    ELSE w_name || ' isn''t NCBI''s scientific name' END
            || ', so it stays under ' || l_genus
            || ', and both forms of its name are matched.' END"""


def _placement_sentence():
    """The tree's placement of the record in a piece of a label GTDB splits."""
    return """'GTDB splits its ' || p_rank || ', ' || p_taxon || '; its nearest genome, '
        || p_accession || ', is in the piece ' || piece
        || ', so it takes that genome''s lineage to ' || p_rank || '.'
        || CASE WHEN p_n > 1 THEN ' The clade around it holds ' || p_n
                || ' pieces of ' || p_taxon || '.' ELSE '' END"""


def _below(rank, also=False):
    """The ranks below rank, and rank too if also, species first."""
    return RANKS[RANKS.index(rank) + (0 if also else 1) :][::-1]


def _listed(ranks, item):
    """SQL for the list of item(r), SQL, for each of ranks, its NULLs left out."""
    items = ", ".join(item(r) for r in ranks)
    return f"list_filter([{items}], lambda x: x IS NOT NULL)"


def _split_taxa(ranks):
    """SQL for 'its <rank>, <taxon>' for each of ranks whose taxon GTDB splits, on the
    columns split_<rank> and own_<rank>."""
    return _listed(
        ranks,
        lambda r: f"CASE WHEN split_{r} THEN {literal(f'its {r}, ')} || own_{r} END",
    )


def _absent_ranks(ranks):
    """SQL for each of ranks whose taxon GTDB doesn't have, whole or split."""
    return _listed(ranks, lambda r: f"CASE WHEN NOT split_{r} THEN {literal(r)} END")


def _english_list(items):
    """SQL for list items as English: 'a', 'a and b', 'a, b and c'."""
    return (
        f"CASE len({items}) WHEN 1 THEN {items}[1] "
        f"ELSE array_to_string({items}[1:len({items}) - 1], ', ') || ' and ' "
        f"|| {items}[len({items})] END"
    )


def _lacking_clause():
    """SQL for the clause naming the ranks below a match that GTDB doesn't have
    whole, on the lists m_split and m_absent: 'GTDB splits its genus, Serratia, and
    its species and family aren't in GTDB'. NULL when there are none."""
    split = "'GTDB splits ' || array_to_string(m_split, ', and ')"
    absent = (
        f"{_english_list('m_absent')} || CASE WHEN len(m_absent) = 1 "
        "THEN ' isn''t in GTDB' ELSE ' aren''t in GTDB' END"
    )
    return f"""CASE WHEN len(m_split) > 0 AND len(m_absent) > 0
            THEN {split} || ', and its ' || {absent}
        WHEN len(m_split) > 0 THEN {split}
        WHEN len(m_absent) > 0 THEN 'Its ' || {absent} END"""


def _match_sentence():
    """The name match: the ranks below its rank that GTDB doesn't have whole, those it
    splits named, and the taxon GTDB has, the record's own, the other form of its
    name's, or NCBI's other name; and, where several lineages matched and no check
    chose among them, that the first in GG2 order is taken."""
    # The taxon "is", where the clause before says what isn't in GTDB.
    tail = "CASE WHEN len(m_absent) > 0 THEN ', is.' ELSE ', is in GTDB.' END"
    return f"""CASE
        WHEN m_method = 'ncbi_synonym' THEN {_lacking_clause()}
            || ', but NCBI''s other name for its ' || m_rank || ', ' || m_taxon
            || {tail}
        WHEN m_rank = {literal(SPECIES)} AND other_form
            THEN 'The species of the other form of its name, ' || m_taxon
                || ', is in GTDB.'
        WHEN m_rank = {literal(SPECIES)}
            THEN 'Its species, ' || m_taxon || ', is in GTDB.'
        WHEN other_form THEN {_lacking_clause()} || '; the ' || m_rank
            || ' of the other form of its name, ' || m_taxon || {tail}
        ELSE {_lacking_clause()} || '; its ' || m_rank || ', ' || m_taxon || {tail}
        END
        || CASE WHEN m_n > 1 THEN ' Its names give ' || m_n || ' lineages at '
                || m_rank || CASE WHEN k_id IS NULL
                                  THEN '; it takes the first in GG2 order.'
                                  ELSE '.' END
                ELSE '' END"""


def _check_sentence():
    """The check of a genus or species matched by name against the nearest genome."""
    genome = "'Its nearest genome, ' || nearest_accession"
    return f"""CASE k_outcome
        WHEN 'agrees' THEN {genome} || ', is in ' || k_taxon || ' too.'
        WHEN 'chosen' THEN {genome} || ', is in ' || k_nearest || ', '
            || CASE chosen_method WHEN 'ncbi_synonym'
                    THEN 'NCBI''s other name for its ' || k_at
                    ELSE 'the ' || k_at || ' of the other form of its name' END
            || ', so it takes ' || k_nearest || '.'
        WHEN 'cut' THEN {genome} || ', is in ' || k_nearest
            || CASE WHEN k_rank IS NULL
                    THEN ', and they share no rank, so it has no lineage.'
                    ELSE ', so it keeps only the ' || k_rank || ' they share.' END
        ELSE {genome}
            || CASE k_outcome
                WHEN 'tied' THEN ', is tied with ' || (n_tied - 1)
                    || ' more, so the tree says nothing of its ' || k_at
                ELSE ', has no ' || k_at || ', so the tree says nothing of it' END
            || CASE WHEN k_rank IS NOT DISTINCT FROM k_at THEN '.'
                    WHEN k_rank IS NULL
                    THEN ', and its candidates share no rank, so it has no lineage.'
                    ELSE ', and it keeps the ' || k_rank || ' its candidates share.'
                    END
        END"""


# Whether the record had a lineage from its names and the tree before the consensus
# parent: a placement, or a name match no check cut to nothing.
_NAMED = "(p_id IS NOT NULL OR (m_rank IS NOT NULL AND (k_id IS NULL OR k_rank IS NOT NULL)))"


def _consensus_sentence():
    """What the consensus parent did, and why. It says that GTDB splits the record's
    genus unless the match's sentence before it has said so."""
    stands = "which stands, since the tree is evidence about the record itself.'"
    said = (
        "p_id IS NULL AND coalesce(list_contains(m_split, "
        f"{literal(f'its {GENUS}, ')} || c_genus), false)"
    )
    return f"""CASE WHEN {said}
            THEN {literal(f"All the genomes of its {GENUS} are in the ")}
            ELSE {literal(f"GTDB splits its {GENUS}, ")} || c_genus
                || ', and all its genomes are in the ' END
        || c_rank || ' ' || c_label || CASE c_outcome
        WHEN 'extended'
            THEN CASE WHEN {_NAMED} THEN ', which agrees with its lineage' ELSE '' END
                || ', so it takes GTDB''s lineage to ' || c_rank || '.'
        WHEN 'replaced' THEN ', which conflicts with its name''s match, so it takes '
            || 'GTDB''s lineage to ' || c_rank || ' instead.'
        WHEN 'placement kept' THEN '; that conflicts with its placement, {stands}
        WHEN 'cut kept' THEN '; that conflicts with what the tree left it, {stands}
        END"""


def _type_strain_sentence():
    """The record's type genomes, how they are linked, and whether they are used."""
    them = "CASE WHEN n_genomes = 1 THEN 'it' ELSE 'them' END"
    keeps = "', so it keeps its name''s lineage.'"
    return f"""'GTDB has ' || n_genomes
        || CASE WHEN n_genomes = 1 THEN ' genome' ELSE ' genomes' END
        || ' of its type strain (' || type_listed || '), linked through NCBI '
        || type_link || CASE t_outcome
        WHEN 'used' THEN CASE WHEN n_genomes = 1
                THEN '; it takes its lineage to ' || t_rank || '.'
                ELSE '; they agree to ' || t_rank || ', which it takes.' END
            || coalesce(' Its nearest genome, ' || nearest_accession
                || ', conflicts with ' || {them} || ' at ' || tree_conflict
                || ', which doesn''t overrule a type genome.', '')
        WHEN 'name_deeper' THEN CASE WHEN n_genomes = 1
                THEN '; its name agrees with it and goes deeper'
                ELSE '; they agree to ' || t_rank
                    || ', and its name agrees with them and goes deeper' END || {keeps}
        WHEN 'contradicted' THEN '; but at ' || tree_conflict
            || ' its name and its nearest genome, ' || nearest_accession
            || ', agree against ' || {them} || {keeps}
        WHEN 'no_shared_rank' THEN '; they share no rank, so they aren''t used.'
        END"""


def _lines_sentence():
    """The lines written for the record, and why it has no secondary line where it
    has none."""
    anchored = at_rank("anchor", lambda r: f"f_lin[{literal(r)}]")
    return f"""CASE WHEN NOT tip THEN 'Not a tip of the tree, so not written.'
        ELSE 'Written to the primary file '
            || coalesce('to ' || {_DEEPEST}, 'with every rank empty') || CASE
            WHEN secondary IS NOT NULL
                THEN '; its secondary line completes it from LTP, with '
                    || CASE sn_source WHEN 'LTP' THEN 'LTP''s species.'
                        WHEN 'GTDB' THEN 'GTDB''s species ' || sn_name || '.'
                        WHEN 'NCBI' THEN 'NCBI''s name ' || sn_name || '.' END
            WHEN f_id IS NULL THEN '.'
            WHEN left_out THEN '. GTDB has its LTP ' || anchor || ', ' || {anchored}
                || ', elsewhere than its lineage, so it has no secondary line.'
            WHEN sn_source = 'none' THEN '. No species is published for it in '
                || line_genus || ', so it has no secondary line.'
            ELSE '. LTP''s lineage can''t complete it, so it has no secondary line.'
            END
        END"""


def _override_sentence(line, replaced, evidence):
    """The override that gives the record its line: SQL on its line in the overrides
    file, the line it replaces in the primary file (NULL for none) and its evidence."""
    return (
        f"'Written to the primary file by line ' || {line} || ' of the overrides file'"
        f" || coalesce(', in place of ' || {replaced}, '') || ': ' || {evidence}"
    )


_OVERRIDE = _override_sentence("o_line", "o_replaced", "o_evidence")


def _decision():
    """The decision: its sentences, in the order the build decides."""
    return f"""concat_ws(' ',
        CASE WHEN kind IS NOT NULL THEN {_correction_sentence()} END,
        CASE WHEN followed IS NOT NULL THEN {_forms_sentence()} END,
        CASE WHEN p_id IS NOT NULL THEN {_placement_sentence()}
             WHEN m_rank IS NOT NULL THEN {_match_sentence()}
             ELSE 'Nothing in its lineage is in GTDB.' END,
        CASE WHEN p_id IS NULL AND k_id IS NOT NULL THEN {_check_sentence()} END,
        CASE WHEN c_outcome IS NOT NULL THEN {_consensus_sentence()} END,
        CASE WHEN t_id IS NOT NULL THEN {_type_strain_sentence()} END,
        CASE WHEN o_line IS NOT NULL THEN {_OVERRIDE} ELSE {_lines_sentence()} END)"""


def _ltp_rows():
    """SQL for the LTP records' rows, with NAMES' columns in order."""
    taxon = at_rank("e.rank", lambda r: f"e.lin[{literal(r)}]")
    own = at_rank("e.rank", lambda r: taxon_value("e.lin", r))
    lineage = at_rank("e.rank", lambda r: taxon_value("l.lin", r))
    piece = at_rank("p.rank", lambda r: f"p.lin[{literal(r)}]")
    # Each rank's own taxon, and whether GTDB has it only in pieces.
    own_taxa = ", ".join(
        f"{taxon_value('l.lin', r)} AS own_{r}, EXISTS (SELECT 1 FROM polyphyly p "
        f"WHERE p.rank = {literal(r)} AND p.is_poly "
        f"AND p.taxon = {taxon_value('l.lin', r)}) AS split_{r}"
        for r in RANKS
    )

    def lacking(listed):
        """SQL for listed, of the ranks below the match's: the match's own rank too
        for a synonym, whose own taxon GTDB doesn't have whole either."""
        return (
            "CASE WHEN e.method = 'ncbi_synonym' "
            f"THEN {at_rank('e.rank', lambda r: listed(_below(r, also=True)))} "
            f"ELSE {at_rank('e.rank', lambda r: listed(_below(r)))} END"
        )

    label = at_rank("c.rank", lambda r: f"c.lin[{literal(r)}]")
    carried = (
        f"CASE k.at WHEN {literal(GENUS)} THEN c.lin[{literal(GENUS)}] "
        f"ELSE c.lin[{literal(SPECIES)}] END"
    )

    def status(form):
        return (
            f"{form}.name || ' (' || {form}.ncbi_status "
            f"|| CASE WHEN {form}.current THEN ', current' ELSE '' END || ')'"
        )

    accessions = "array_to_string(list_sort(list(DISTINCT a.accession)), {sep})"
    link = (
        "'taxid ' || t.taxid || ', ' || t.name || CASE WHEN t.name_class <> "
        f"{literal(SCIENTIFIC)} THEN ' (' || t.name_class || ')' ELSE '' END"
    )
    return f"""
    WITH
    tips AS (SELECT name AS id FROM tree WHERE is_tip),
    accessions AS (SELECT id, accession, lin FROM gtdb_lineage),
    corrected AS (
        SELECT c.accession AS id, c.kind, c.original, c.corrected, v.evidence
        FROM ltp_corrections c JOIN ltp_correction_evidence v USING (accession)
        WHERE c.outcome = 'applied'
    ),
    forms AS (
        SELECT w.id, w.current AS followed, w.name AS w_name, w.genus AS w_genus,
               l.name AS l_name, l.genus AS l_genus, l.ncbi_status AS l_status,
               'written ' || {status("w")} || '; lineage ' || {status("l")}
                   AS name_forms
        FROM ltp_name_forms w
        JOIN ltp_name_forms l ON l.id = w.id AND l.form = 'lineage'
        WHERE w.form = 'written'
    ),
    taxa AS (
        SELECT id, string_agg(taxid || ' ' || name || ' (' || name_class || ')', '; '
                              ORDER BY taxid, name, name_class) AS ncbi_taxa
        FROM (SELECT DISTINCT id, taxid, name, name_class FROM ltp_name_taxa)
        GROUP BY id
    ),
    types AS (
        SELECT t.id, {accessions.format(sep="'; '")} AS type_genomes,
               {accessions.format(sep="', '")} AS type_listed,
               array_to_string(list_sort(list(DISTINCT {link})), ' and ') AS type_link
        FROM type_strain_genomes t JOIN accessions a ON a.id = t.gtdb_id
        GROUP BY t.id
    ),
    nearest AS (
        SELECT n.id, n.n_tied, a.accession AS nearest_accession,
               a.accession || {literal(", " + TAGS[GENUS])}
                   || coalesce(a.lin[{literal(GENUS)}], '')
                   || {literal(", " + TAGS[SPECIES])}
                   || coalesce(a.lin[{literal(SPECIES)}], '') || ', distance '
                   || round(n.distance, 6)::VARCHAR
                   || CASE WHEN n.n_tied > 1
                           THEN ', tied with ' || (n.n_tied - 1) || ' more'
                           ELSE '' END AS nearest_genome
        FROM nearest_genome n JOIN accessions a ON a.id = n.gtdb_id
    ),
    own_taxa AS (
        SELECT l.id, {own_taxa}
        FROM ltp_lineage l
    ),
    matched AS (
        SELECT e.id, e.rank AS m_rank, e.method AS m_method,
               e.n_alternatives AS m_n, {taxon} AS m_taxon,
               e.method = 'exact' AND e.id IN (SELECT id FROM ltp_name_forms)
                   AND {own} IS DISTINCT FROM {lineage} AS other_form,
               {lacking(_split_taxa)} AS m_split,
               {lacking(_absent_ranks)} AS m_absent
        FROM exact_assignment e
        JOIN ltp_lineage l USING (id)
        JOIN own_taxa USING (id)
    ),
    placed AS (
        SELECT p.id, p.id AS p_id, p.rank AS p_rank, p.n_alternatives AS p_n,
               a.accession AS p_accession, c.taxon AS p_taxon, {piece} AS piece
        FROM phylo_assignment p
        JOIN accessions a ON a.id = p.matched_gtdb_id
        JOIN phylo_candidates c ON c.id = p.id AND c.rank = p.rank AND c.accepted
    ),
    checks AS (
        SELECT id, {literal(GENUS)} AS at, genus AS taxon, nearest_genus AS nearest,
               outcome, rank FROM genus_checks
        UNION ALL
        SELECT id, {literal(SPECIES)}, species, nearest_species, outcome, rank
        FROM species_checks
    ),
    checked AS (
        SELECT k.id, k.id AS k_id, k.at AS k_at, k.taxon AS k_taxon,
               k.nearest AS k_nearest, k.outcome AS k_outcome, k.rank AS k_rank,
               (SELECT min(c.method) FROM exact_candidates c
                WHERE c.id = k.id AND c.rank = k.at AND {carried} = k.nearest)
                   AS chosen_method
        FROM checks k
    ),
    consensus AS (
        SELECT c.id, c.outcome AS c_outcome, c.rank AS c_rank, {label} AS c_label,
               {taxon_value("l.lin", GENUS)} AS c_genus
        FROM consensus_cases c JOIN ltp_lineage l USING (id)
        WHERE c.outcome IS NOT NULL
    ),
    strains AS (
        SELECT id, id AS t_id, rank AS t_rank, n_genomes, tree_conflict,
               outcome AS t_outcome
        FROM type_strain_assignment
    ),
    filled AS (
        SELECT id, id AS f_id, left_out, anchor, lin AS f_lin FROM secondary_fill
    ),
    named AS (
        SELECT id, source AS sn_source, name AS sn_name, line_genus
        FROM secondary_names
    ),
    overridden AS (
        SELECT id, line AS o_line, rank AS o_rank, replaced_line AS o_replaced,
               evidence AS o_evidence
        FROM override_tips
    ),
    records AS (
        SELECT r.accession AS id, r.species AS name, r.lineage AS input_lineage,
               r.accession IN (SELECT id FROM tips) AS tip, a.lin, a.method, a.rank,
               a.n_alternatives
        FROM ltp_raw r JOIN ltp_assignment a ON a.id = r.accession
    ),
    joined AS (
        SELECT *
        FROM records
        LEFT JOIN corrected USING (id)
        LEFT JOIN forms USING (id)
        LEFT JOIN taxa USING (id)
        LEFT JOIN types USING (id)
        LEFT JOIN nearest USING (id)
        LEFT JOIN matched USING (id)
        LEFT JOIN placed USING (id)
        LEFT JOIN checked USING (id)
        LEFT JOIN consensus USING (id)
        LEFT JOIN strains USING (id)
        LEFT JOIN filled USING (id)
        LEFT JOIN named USING (id)
        LEFT JOIN overridden USING (id)
        LEFT JOIN (SELECT id, lineage AS secondary FROM taxonomy_secondary) USING (id)
        LEFT JOIN (SELECT id, lineage AS primary_line FROM taxonomy_primary) USING (id)
    )
    SELECT id, 'LTP' AS source, id AS accession, name, input_lineage,
           CASE WHEN tip THEN 'yes' ELSE 'no' END AS in_tree,
           primary_line AS {identifier("primary")}, secondary,
           CASE WHEN o_line IS NULL THEN method ELSE 'override' END AS method,
           CASE WHEN o_line IS NULL THEN rank ELSE o_rank END AS rank,
           CASE WHEN o_line IS NULL THEN n_alternatives END AS n_alternatives,
           {_decision()} AS decision,
           kind || ': ' || original || ' → ' || corrected || ' (' || evidence || ')'
               AS correction,
           name_forms, ncbi_taxa, type_genomes,
           t_outcome || coalesce(', tree conflicts at ' || tree_conflict, '')
               AS type_strain,
           m_method || ' ' || m_rank || ': ' || m_taxon
               || CASE WHEN m_n > 1 THEN ', 1 of ' || m_n ELSE '' END AS name_match,
           nearest_genome,
           p_rank || ': ' || piece || ', beside ' || p_accession
               || CASE WHEN p_n > 1 THEN ', ' || p_n || ' pieces in its clade'
                       ELSE '' END AS placement,
           k_at || ' ' || k_taxon || ': ' || k_outcome || ', '
               || coalesce('kept to ' || k_rank, 'nothing kept') AS checks,
           c_outcome || ': ' || c_rank || ' ' || c_label AS consensus,
           CASE WHEN tip AND o_line IS NULL
                THEN CASE sn_source WHEN 'none' THEN 'none'
                          ELSE sn_source || ': ' || sn_name END
           END AS secondary_name,
           NULL::VARCHAR AS used_by
    FROM joined"""


def _gtdb_rows():
    """SQL for the GTDB genomes' rows, with NAMES' columns in order: every genome
    read, those with only a domain included."""
    species = remove_tag(field("r.gtdb_taxonomy", SPECIES), SPECIES)
    empty = ", ".join(
        f"NULL::VARCHAR AS {identifier(name)}"
        for name in NAMES[NAMES.index("correction") : NAMES.index("used_by")]
    )
    return f"""
    WITH
    tips AS (SELECT name AS id FROM tree WHERE is_tip),
    type_of AS (
        SELECT gtdb_id AS id, 'type genome of '
               || array_to_string(list_sort(list(DISTINCT id)), ', ') AS text
        FROM type_strain_genomes GROUP BY gtdb_id
    ),
    nearest_of AS (
        SELECT gtdb_id AS id, 'nearest genome of '
               || string_agg(id, ', ' ORDER BY id) AS text
        FROM nearest_genome GROUP BY gtdb_id
    ),
    genomes AS (
        SELECT {g_accession("r.accession")} AS id, r.accession, {species} AS name,
               r.gtdb_taxonomy, g.accession IS NOT NULL AS searched
        FROM gtdb_raw r LEFT JOIN gtdb_lineage g ON g.accession = r.accession
    )
    SELECT x.id, 'GTDB' AS source, x.accession, x.name,
           x.gtdb_taxonomy AS input_lineage,
           CASE WHEN x.id IN (SELECT id FROM tips) THEN 'yes' ELSE 'no' END AS in_tree,
           p.lineage AS {identifier("primary")}, NULL::VARCHAR AS secondary,
           CASE WHEN o.id IS NOT NULL THEN 'override' END AS method,
           o.rank, NULL::BIGINT AS n_alternatives,
           CASE WHEN o.id IS NOT NULL
                THEN CASE WHEN NOT x.searched
                          THEN 'GTDB gives it only a domain, so it isn''t searched. '
                          ELSE '' END
                     || {_override_sentence("o.line", "o.replaced_line", "o.evidence")}
                WHEN NOT x.searched
                THEN 'GTDB gives it only a domain, so it is neither written nor '
                     || 'searched.'
                WHEN p.id IS NOT NULL
                THEN 'A tip of the tree, written to the primary file with its GTDB '
                     || 'lineage.'
                ELSE 'Not a tip of the tree, so not written.' END AS decision,
           {empty},
           nullif(concat_ws('; ', t.text, n.text), '') AS used_by
    FROM genomes x
    LEFT JOIN taxonomy_primary p ON p.id = x.id
    LEFT JOIN override_tips o ON o.id = x.id
    LEFT JOIN type_of t ON t.id = x.id
    LEFT JOIN nearest_of n ON n.id = x.id"""


def _tree_rows():
    """SQL for the rows of the tips no input has a record of, each given its line by
    an override, with NAMES' columns in order."""
    empty = ", ".join(
        f"NULL::VARCHAR AS {identifier(name)}"
        for name in NAMES[NAMES.index("correction") :]
    )
    return f"""
    SELECT o.id, 'tree' AS source, NULL::VARCHAR AS accession, NULL::VARCHAR AS name,
           NULL::VARCHAR AS input_lineage, 'yes' AS in_tree,
           p.lineage AS {identifier("primary")}, NULL::VARCHAR AS secondary,
           'override' AS method, o.rank, NULL::BIGINT AS n_alternatives,
           {_override_sentence("o.line", "o.replaced_line", "o.evidence")} AS decision,
           {empty}
    FROM override_tips o JOIN taxonomy_primary p ON p.id = o.id
    WHERE o.source = 'tree'"""


# Each source, in the order of the rows, in the table and the file.
_SOURCES = ("LTP", "GTDB", "tree")
_ORDER = (
    "list_position([" + ", ".join(literal(s) for s in _SOURCES) + "], source), id, "
    "accession"
)


def build_ledger(con):
    """Create ledger, one row per record the build read, with the columns NAMES
    lists: LTP's records, then GTDB's genomes, each in id order. Needs every table of
    a build. No field is empty: a value that doesn't apply is NULL."""
    columns = ", ".join(
        identifier(name)
        if name == "n_alternatives"
        else f"nullif({identifier(name)}, '') AS {identifier(name)}"
        for name in NAMES
    )
    con.execute(
        f"""CREATE TABLE ledger AS
        SELECT {columns} FROM (
            ({_ltp_rows()}) UNION ALL ({_gtdb_rows()}) UNION ALL ({_tree_rows()}))
        ORDER BY {_ORDER}"""
    )
    counts = dict(
        con.execute("SELECT source, count(*) FROM ledger GROUP BY source").fetchall()
    )
    for source in _SOURCES:
        if source in counts:
            log.info("ledger: %d %s records", counts[source], source)


def _header(con, prefix, outputs):
    """The header block's lines, for the ledger of the build on con written beside
    outputs, (path, size, SHA-256) of the two files."""
    versions = dict(con.execute("SELECT item, version FROM build_info").fetchall())
    roles = "[" + ", ".join(literal(role) for role in ROLES) + "]"
    inputs = [
        f"# input: {role}; source: {source}"
        + (f"; release: {release}" if release is not None else "")
        + f"; path: {path}; bytes: {size}; sha256: {sha256}"
        for role, source, release, path, size, sha256 in con.execute(
            "SELECT role, source, release, path, bytes, sha256 FROM build_inputs "
            f"ORDER BY list_position({roles}, role), path"
        ).fetchall()
    ]
    counts = dict(
        con.execute("SELECT source, count(*) FROM ledger GROUP BY source").fetchall()
    )
    ltp, gtdb, tree = (counts.get(source, 0) for source in _SOURCES)
    written = datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
    return [
        DESCRIPTION if not tree else _WITH_TREE,
        f"# build: {prefix}",
        f"# written: {written}",
        f"# software: miintax {versions['miintax']}; DuckDB {versions['duckdb']}; "
        f"miint {versions['miint']}",
        *inputs,
        *[
            f"# output: {os.path.basename(path)}; bytes: {size}; sha256: {sha256}"
            for path, size, sha256 in outputs
        ],
        VIOLATED if violated(con) else "# invariants: all hold",
        *[f"# invariant: {line}" for line in headlines(con)],
        f"# rows: {ltp + gtdb + tree:,}: {counted(ltp, 'LTP record')}, then "
        f"{counted(gtdb, 'GTDB genome')}"
        + (f", then {counted(tree, 'tip')} from the tree" if tree else "")
        + ", each in id order",
        *FORMAT,
        *[
            f"# column {name}: {meaning} Empty: {empty}"
            for name, meaning, empty in COLUMNS
        ],
        *[f"# value {column} = {value}: {meaning}" for column, value, meaning in CODES],
    ]


def check_ledger(con, prefix):
    """Raise ValueError, naming the records, if a field of the ledger table holds a tab,
    a line break, '#' or '"', which the reader the header gives would misread, so
    <prefix>.ledger.tsv.gz can't be written. Run it before writing the files the
    ledger describes, so a ledger that can't be written leaves no file."""
    unreadable = " OR ".join(
        f"coalesce(regexp_matches({identifier(name)}::VARCHAR, "
        f"{literal(LEDGER_UNWRITABLE)}), false)"
        for name in NAMES
    )
    bad = sample(con, f"SELECT id FROM ledger WHERE {unreadable} ORDER BY id")
    if bad:
        raise ValueError(
            f"cannot write {prefix}.ledger.tsv.gz: these records have a field holding "
            f"a tab, a line break, '#' or '\"', which its readers would misread: {bad}"
        )


def write_ledger(con, prefix):
    """Write the ledger table, after its header block, to <prefix>.ledger.tsv.gz:
    UTF-8, tab-separated, gzipped. Return the path.

    The header records the SHA-256 of <prefix>.primary.tsv and <prefix>.secondary.tsv,
    so it raises ValueError, naming the file, without them. It raises ValueError
    instead of writing, naming the records, if a field holds a tab, a line break, '#'
    or '"', which the reader the header gives would misread (check_ledger). The file
    goes to '<path>.part' first and is renamed into place, so path never holds a
    partial file."""
    path = f"{prefix}.ledger.tsv.gz"
    check_ledger(con, prefix)
    outputs = []
    for name in FILES:
        output = f"{prefix}.{name}.tsv"
        if not os.path.isfile(output):
            raise ValueError(
                f"cannot write {path}: {output} doesn't exist, and the ledger is "
                "written only with the two files"
            )
        outputs.append((output, *checksum(con, output)))
    header = _header(con, prefix, outputs)
    lines = " UNION ALL ".join(
        f"SELECT {i} AS n, {literal(line)} AS line" for i, line in enumerate(header)
    )
    fields = ", ".join(f"coalesce({identifier(n)}::VARCHAR, '')" for n in NAMES)
    tab = "chr(9)"
    partial = f"{path}.part"
    con.execute(
        f"""COPY (
            SELECT line FROM (
                SELECT 0 AS part, n, line FROM ({lines})
                UNION ALL
                SELECT 1, 0, {literal(chr(9).join(NAMES))}
                UNION ALL
                SELECT 2, row_number() OVER (ORDER BY {_ORDER}),
                       array_to_string([{fields}], {tab})
                FROM ledger
            )
            ORDER BY part, n
        ) TO {literal(partial)}
        (FORMAT csv, HEADER false, QUOTE '', ESCAPE '', DELIMITER {tab},
         COMPRESSION gzip)"""
    )
    os.replace(partial, path)
    n = con.execute("SELECT count(*) FROM ledger").fetchone()[0]
    log.info("%s: %d records", path, n)
    return path
