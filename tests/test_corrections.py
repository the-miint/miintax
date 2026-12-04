"""LTP's per-record corrections: spelling fixes, renamings and lineage fixes, each
stating the value it expects, and each checked at every build against the NCBI names
and the GTDB loaded. Each test writes its own small LTP csv and corrections file, and
creates gtdb_lineage and ncbi_names from rows."""

import json
import logging
import tomllib
from pathlib import Path

import pytest
from input_files import write_build_inputs, write_ltp

import miintax.corrections
from miintax.corrections import LTP_CORRECTIONS, correct_ltp
from miintax.lineage import parse_lineages
from miintax.pipeline import build
from miintax.sources import load_ltp

YERSINIA = (
    "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;"
    "Yersinia"
)
HALOMONAS = (
    "Bacteria;Pseudomonadota;Gammaproteobacteria;Oceanospirillales;Halomonadaceae;"
    "Halomonas"
)
BORRELIA = "Bacteria;Spirochaetota;Spirochaetia;Spirochaetales;Borreliaceae;Borrelia"
BREVIBACTERIUM = (
    "Bacteria;Actinomycetota;Actinomycetes;Micrococcales;Brevibacteriaceae;"
    "Brevibacterium"
)
BACILLACEAE = "Bacteria;Bacillota;Bacilli;Caryophanales;Bacillaceae"
AJ288899 = (
    "Bacteria;Bdellovibrionota;Bdellovibrionota;Bdellovibrionia;Bdellovibrionales;"
    "Bdellovibrionaceae;Bdellovibrio"
)
HQ223108 = (
    "Bacteria;Actinomycetota;;Thermoleophilia;Solirubrobacterales;"
    "Solirubrobacteraceae;Solirubrobacter"
)

# NCBI's scientific names, as ncbi_names rows.
NCBI = [
    (1604335, "Yersinia rochesterensis", "scientific name", "species"),
    (2717286, "Billgrantia bachuensis", "scientific name", "species"),
    (2717286, "Halomonas bachuensis", "synonym", "species"),
    (57863, "Borreliella turdi", "scientific name", "species"),
    (57863, "Borrelia turdi", "synonym", "species"),
    (450367, "Peribacillus frigoritolerans", "scientific name", "species"),
]
# GTDB's genomes, as (id, lineage). GTDB splits Halomonas, so its species is
# Halomonas_A bachuensis.
GTDB = [
    (
        "G000000001",
        "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;"
        "f__Halomonadaceae;g__Halomonas_A;s__Halomonas_A bachuensis",
    ),
    (
        "G000000002",
        "d__Bacteria;p__Spirochaetota;c__Spirochaetia;o__Borreliales;"
        "f__Borreliaceae;g__Borreliella;s__Borreliella turdi",
    ),
    (
        "G000000003",
        "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__DSM-1321;"
        "g__Peribacillus;s__Peribacillus frigoritolerans",
    ),
]


def spelling(accession, original, corrected, taxid, evidence="a typo"):
    return {
        "accession": accession,
        "kind": "spelling",
        "original": original,
        "corrected": corrected,
        "ncbi_taxid": taxid,
        "evidence": evidence,
    }


def renaming(accession, original, corrected, taxid):
    return {**spelling(accession, original, corrected, taxid), "kind": "renaming"}


def lineage_fix(accession, original, corrected):
    return {
        "accession": accession,
        "kind": "lineage",
        "original": original,
        "corrected": corrected,
        "ncbi_taxid": None,
        "evidence": "an LTP typo",
    }


TURDI = renaming("D67022", "Borrelia turdi", "Borreliella turdi", 57863)


def write_corrections(path, records):
    """A corrections file: one JSON object per line."""
    path.write_text("".join(json.dumps(record) + "\n" for record in records))
    return str(path)


def load(con, tmp_path, ltp, gtdb=GTDB, ncbi=NCBI):
    """Load LTP records from a csv; create gtdb_lineage from (id, lineage) pairs and
    ncbi_names from rows, as load_gtdb and load_ncbi create them."""
    load_ltp(con, write_ltp(tmp_path / "ltp.csv", ltp))
    con.execute("CREATE TABLE gtdb_text (id VARCHAR, lineage VARCHAR)")
    if gtdb:
        con.executemany("INSERT INTO gtdb_text VALUES (?, ?)", list(gtdb))
    parse_lineages(con, "gtdb_text", "id", "lineage", "gtdb_lineage")
    con.execute(
        "CREATE TABLE ncbi_names "
        "(taxid BIGINT, name VARCHAR, name_class VARCHAR, rank VARCHAR)"
    )
    if ncbi:
        con.executemany("INSERT INTO ncbi_names VALUES (?, ?, ?, ?)", list(ncbi))


def correct(con, tmp_path, records, ltp, gtdb=GTDB, ncbi=NCBI):
    """Load the inputs (see load), apply the corrections records, and return
    {id: lineage string} from ltp_lineage."""
    load(con, tmp_path, ltp, gtdb, ncbi)
    correct_ltp(con, write_corrections(tmp_path / "corrections.ndjson", records))
    return dict(con.execute("SELECT id, lineage FROM ltp_lineage").fetchall())


def outcomes(con):
    return dict(
        con.execute("SELECT accession, outcome FROM ltp_corrections").fetchall()
    )


def species_of(con, accession):
    return con.execute(
        "SELECT lin['genus'], gtdb_species_label(lin['species'])['epithet'] "
        "FROM ltp_lineage WHERE id = ?",
        [accession],
    ).fetchone()


# --- applied ---------------------------------------------------------------------------


def test_a_spelling_fix_ncbi_confirms_is_applied(con, tmp_path):
    """LTP 10_2024 truncates KJ606916's epithet. NCBI's scientific name for its taxid
    is the corrected name, which is enough for a spelling fix, though GTDB lacks the
    species. The corrected name reaches the lineage the passes match."""
    got = correct(
        con,
        tmp_path,
        [
            spelling(
                "KJ606916", "Yersinia rochesterensi", "Yersinia rochesterensis", 1604335
            )
        ],
        [("KJ606916", "Yersinia rochesterensi", YERSINIA)],
    )
    assert got == {"KJ606916": YERSINIA + ";Yersinia rochesterensis"}
    assert species_of(con, "KJ606916") == ("Yersinia", "rochesterensis")
    assert outcomes(con) == {"KJ606916": "applied"}


def test_a_spelling_fix_gtdb_confirms_is_applied(con, tmp_path):
    """NCBI files MT180568 in another genus, Billgrantia, so only GTDB confirms the
    spelling, which is enough. GTDB's suffix (Halomonas_A) doesn't count against it: the
    names are compared as base names."""
    got = correct(
        con,
        tmp_path,
        [spelling("MT180568", "Halomonas bachuensi", "Halomonas bachuensis", 2717286)],
        [("MT180568", "Halomonas bachuensi", HALOMONAS)],
    )
    assert got == {"MT180568": HALOMONAS + ";Halomonas bachuensis"}
    assert outcomes(con) == {"MT180568": "applied"}


def test_a_renaming_moves_the_record_to_the_corrected_genus(con, tmp_path):
    """The parser takes a species' genus from the lineage, so a renaming sets the
    lineage's genus too. LTP has no Borreliella record to place the genus, so the ranks
    above it stay the record's own."""
    got = correct(con, tmp_path, [TURDI], [("D67022", "Borrelia turdi", BORRELIA)])
    assert got == {
        "D67022": (
            "Bacteria;Spirochaetota;Spirochaetia;Spirochaetales;Borreliaceae;"
            "Borreliella;Borreliella turdi"
        )
    }
    assert species_of(con, "D67022") == ("Borreliella", "turdi")
    assert outcomes(con) == {"D67022": "applied"}


def test_a_renaming_takes_ltps_placement_of_the_corrected_genus(con, tmp_path):
    """AM747813, Brevibacterium frigoritolerans, is Peribacillus frigoritolerans, which
    is in another phylum. LTP files its other Peribacillus records under Bacillaceae,
    so the renamed record takes those ranks above the genus, rather than keep
    Brevibacteriaceae's above a genus LTP puts elsewhere."""
    got = correct(
        con,
        tmp_path,
        [
            renaming(
                "AM747813",
                "Brevibacterium frigoritolerans",
                "Peribacillus frigoritolerans",
                450367,
            )
        ],
        [
            ("AM747813", "Brevibacterium frigoritolerans", BREVIBACTERIUM),
            ("AB000001", "Peribacillus simplex", BACILLACEAE + ";Peribacillus"),
            ("AB000002", "Peribacillus muralis", BACILLACEAE + ";Peribacillus"),
        ],
    )
    assert got["AM747813"] == (
        BACILLACEAE + ";Peribacillus;Peribacillus frigoritolerans"
    )


def test_a_renaming_keeps_its_ranks_where_ltp_files_the_genus_twice(con, tmp_path):
    """When LTP's records of the corrected genus disagree above it, LTP gives no one
    placement, and the record keeps its own ranks above the corrected genus."""
    got = correct(
        con,
        tmp_path,
        [
            renaming(
                "AM747813",
                "Brevibacterium frigoritolerans",
                "Peribacillus frigoritolerans",
                450367,
            )
        ],
        [
            ("AM747813", "Brevibacterium frigoritolerans", BREVIBACTERIUM),
            ("AB000001", "Peribacillus simplex", BACILLACEAE + ";Peribacillus"),
            (
                "AB000002",
                "Peribacillus muralis",
                "Bacteria;Bacillota;Bacilli;Bacillales;Bacillaceae;Peribacillus",
            ),
        ],
    )
    assert got["AM747813"] == (
        "Bacteria;Actinomycetota;Actinomycetes;Micrococcales;Brevibacteriaceae;"
        "Peribacillus;Peribacillus frigoritolerans"
    )


@pytest.mark.parametrize(
    "accession, species, lineage, expected",
    [
        (
            "AJ288899",
            "Bdellovibrio exovorus",
            AJ288899,
            "Bacteria;Bdellovibrionota;Bdellovibrionia;Bdellovibrionales;"
            "Bdellovibrionaceae;Bdellovibrio;Bdellovibrio exovorus",
        ),
        (
            "HQ223108",
            "Solirubrobacter ginsenosidimutans",
            HQ223108,
            "Bacteria;Actinomycetota;Thermoleophilia;Solirubrobacterales;"
            "Solirubrobacteraceae;Solirubrobacter;Solirubrobacter ginsenosidimutans",
        ),
    ],
)
def test_a_lineage_fix_removes_a_repeated_or_empty_rank(
    con, tmp_path, accession, species, lineage, expected
):
    """AJ288899's lineage repeats Bdellovibrionota, and HQ223108's has an empty rank
    after Actinomycetota; either shifts every rank below it. pltax fixed both in its
    code; they are now corrections, which need no external evidence."""
    fixed = expected.rsplit(";", 1)[0]
    got = correct(
        con,
        tmp_path,
        [lineage_fix(accession, lineage, fixed)],
        [(accession, species, lineage)],
        gtdb=(),
        ncbi=(),
    )
    assert got == {accession: expected}
    assert outcomes(con) == {accession: "applied"}


def test_the_original_is_matched_after_normalization(con, tmp_path):
    """LTP 10_2024's GQ259742 ends in a space, and others in a non-breaking space. A
    correction states the normalized value, so it still matches."""
    correct(
        con,
        tmp_path,
        [
            spelling(
                "KJ606916", "Yersinia rochesterensi", "Yersinia rochesterensis", 1604335
            )
        ],
        [("KJ606916", "Yersinia rochesterensi ", YERSINIA)],
    )
    assert outcomes(con) == {"KJ606916": "applied"}


# --- not applied -----------------------------------------------------------------------


def test_a_correction_ltp_already_has_is_left_and_counted(con, tmp_path, caplog):
    """A later LTP release may fix a name itself. The correction then finds the
    corrected value, changes nothing, and is counted."""
    caplog.set_level(logging.INFO, logger="miintax")
    got = correct(
        con,
        tmp_path,
        [
            spelling(
                "KJ606916", "Yersinia rochesterensi", "Yersinia rochesterensis", 1604335
            )
        ],
        [("KJ606916", "Yersinia rochesterensis", YERSINIA)],
    )
    assert got == {"KJ606916": YERSINIA + ";Yersinia rochesterensis"}
    assert outcomes(con) == {"KJ606916": "already corrected"}
    assert "ltp_corrections: already corrected: 1" in caplog.text


def test_a_correction_for_a_record_ltp_lacks_does_not_apply(con, tmp_path, caplog):
    """A later LTP release may drop a record. Its correction doesn't apply, changes
    nothing, and is counted."""
    caplog.set_level(logging.INFO, logger="miintax")
    got = correct(
        con, tmp_path, [TURDI], [("KJ606916", "Yersinia rochesterensi", YERSINIA)]
    )
    assert got == {"KJ606916": YERSINIA + ";Yersinia rochesterensi"}
    assert outcomes(con) == {"D67022": "not in input"}
    assert "ltp_corrections: not in input: 1" in caplog.text


@pytest.mark.parametrize(
    "lineage, outcome",
    [
        (BORRELIA[: -len("Borrelia")] + "Borreliella", "already corrected"),
        (BORRELIA, "stale"),
    ],
)
def test_a_renaming_is_already_corrected_only_with_its_genus_too(
    con, tmp_path, lineage, outcome
):
    """A renaming corrects the species and the lineage's genus. A record with the
    corrected species under the original genus has neither the original value nor the
    corrected one: it is stale, and the build fails."""
    records = [("D67022", "Borreliella turdi", lineage)]
    if outcome == "stale":
        with pytest.raises(ValueError, match="D67022"):
            correct(con, tmp_path, [TURDI], records)
    else:
        correct(con, tmp_path, [TURDI], records)
    assert outcomes(con) == {"D67022": outcome}


def test_stale_corrections_fail_the_build_naming_each(con, tmp_path):
    """A correction whose record LTP has changed in some other way may no longer be
    right, so the build fails, naming every such record with the value found and the
    value expected. A renaming is stale too when the lineage's genus isn't the original
    name's."""
    with pytest.raises(ValueError) as error:
        correct(
            con,
            tmp_path,
            [
                spelling(
                    "KJ606916",
                    "Yersinia rochesterensi",
                    "Yersinia rochesterensis",
                    1604335,
                ),
                lineage_fix(
                    "AJ288899", AJ288899, AJ288899.replace(";Bdellovibrionota", "", 1)
                ),
                TURDI,
            ],
            [
                ("KJ606916", "Yersinia pestis", YERSINIA),
                ("AJ288899", "Bdellovibrio exovorus", BORRELIA),
                ("D67022", "Borrelia turdi", BREVIBACTERIUM),
            ],
        )
    message = str(error.value)
    assert (
        "KJ606916 has 'Yersinia pestis', expected 'Yersinia rochesterensi'" in message
    )
    assert "AJ288899" in message
    assert "D67022" in message and "'Brevibacterium'" in message
    assert set(outcomes(con).values()) == {"stale"}


@pytest.mark.parametrize(
    "record, ltp, why",
    [
        (
            spelling(
                "KJ606916", "Yersinia rochesterensi", "Yersinia rochesterensia", 1604335
            ),
            ("KJ606916", "Yersinia rochesterensi", YERSINIA),
            "NCBI does not confirm it, GTDB does not confirm it",
        ),
        (
            renaming(
                "MT180568", "Halomonas bachuensi", "Billgrantia bachuensis", 2717286
            ),
            ("MT180568", "Halomonas bachuensi", HALOMONAS),
            "NCBI confirms it, GTDB does not confirm it",
        ),
        (
            renaming("D67022", "Borrelia turdi", "Borreliella turdi", 1),
            ("D67022", "Borrelia turdi", BORRELIA),
            "NCBI does not confirm it, GTDB confirms it",
        ),
        (
            lineage_fix("AJ288899", AJ288899, "Bacteria;Bdellovibrionota"),
            ("AJ288899", "Bdellovibrio exovorus", AJ288899),
            "removes more than empty and repeated ranks",
        ),
    ],
)
def test_a_correction_without_evidence_is_skipped_with_a_warning(
    con, tmp_path, caplog, record, ltp, why
):
    """Every correction is checked against the inputs at every build, since NCBI and
    GTDB change between releases. A spelling fix needs NCBI's scientific name for the
    taxid or a GTDB species; a renaming needs both; a lineage fix may only remove empty
    and repeated ranks. Without that, the record is left as LTP has it, and a warning
    names it and says which source doesn't confirm it."""
    caplog.set_level(logging.INFO, logger="miintax")
    accession, species, lineage = ltp
    got = correct(con, tmp_path, [record], [ltp])
    assert got == {accession: f"{lineage};{species}"}
    assert outcomes(con) == {accession: "no evidence"}
    warnings = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert len(warnings) == 1
    assert accession in warnings[0] and "no evidence" in warnings[0]
    assert why in warnings[0]
    assert "ltp_corrections: no evidence: 1" in caplog.text


@pytest.mark.parametrize(
    "ncbi",
    [
        [(1604335, "Yersinia rochesterensis", "synonym", "species")],
        [(9, "Yersinia rochesterensis", "scientific name", "species")],
    ],
    ids=["a synonym of the taxid", "another taxid's scientific name"],
)
def test_ncbi_confirms_only_with_the_taxids_scientific_name(con, tmp_path, ncbi):
    """NCBI confirms a name only when it is the scientific name of the correction's
    own taxid: a synonym, or another taxon's name, says nothing about this record."""
    correct(
        con,
        tmp_path,
        [
            spelling(
                "KJ606916", "Yersinia rochesterensi", "Yersinia rochesterensis", 1604335
            )
        ],
        [("KJ606916", "Yersinia rochesterensi", YERSINIA)],
        gtdb=(),
        ncbi=ncbi,
    )
    assert outcomes(con) == {"KJ606916": "no evidence"}


# --- the table, the log and the file ---------------------------------------------------


def test_ltp_corrections_records_each_correction(con, tmp_path):
    """ltp_corrections keeps each correction, the value LTP has, whether NCBI and GTDB
    confirm it (NULL for a lineage fix, which needs neither) and its outcome, for
    inspection in the build's database."""
    fixed = AJ288899.replace(";Bdellovibrionota", "", 1)
    correct(
        con,
        tmp_path,
        [
            spelling(
                "MT180568", "Halomonas bachuensi", "Halomonas bachuensis", 2717286
            ),
            lineage_fix("AJ288899", AJ288899, fixed),
        ],
        [
            ("MT180568", "Halomonas bachuensi", HALOMONAS),
            ("AJ288899", "Bdellovibrio exovorus", AJ288899),
        ],
    )
    got = con.execute("SELECT * FROM ltp_corrections ORDER BY accession").fetchall()
    assert got == [
        ("AJ288899", "lineage", AJ288899, fixed, AJ288899, None, None, "applied"),
        (
            "MT180568",
            "spelling",
            "Halomonas bachuensi",
            "Halomonas bachuensis",
            "Halomonas bachuensi",
            False,
            True,
            "applied",
        ),
    ]


def test_the_log_counts_every_outcome(con, tmp_path, caplog):
    """Each outcome's count is logged, zero included, so a build's log shows what the
    corrections did."""
    caplog.set_level(logging.INFO, logger="miintax")
    correct(con, tmp_path, [TURDI], [("D67022", "Borrelia turdi", BORRELIA)])
    for line in (
        "ltp_corrections: applied: 1",
        "ltp_corrections: already corrected: 0",
        "ltp_corrections: not in input: 0",
        "ltp_corrections: no evidence: 0",
    ):
        assert line in caplog.text


def test_an_empty_file_corrects_nothing(con, tmp_path):
    """An empty corrections file is how a build runs without corrections."""
    load(con, tmp_path, [("KJ606916", "Yersinia rochesterensi", YERSINIA)])
    path = tmp_path / "none.ndjson"
    path.write_text("")
    correct_ltp(con, str(path))
    assert con.execute("SELECT count(*) FROM ltp_corrections").fetchone()[0] == 0
    got = con.execute("SELECT lineage FROM ltp_lineage").fetchone()[0]
    assert got == YERSINIA + ";Yersinia rochesterensi"


GOOD = spelling(
    "KJ606916", "Yersinia rochesterensi", "Yersinia rochesterensis", 1604335
)


@pytest.mark.parametrize(
    "line, problem",
    [
        ("not json", "not JSON"),
        ("[1, 2]", "not a JSON object"),
        (json.dumps({**GOOD, "kind": "typo"}), "unknown kind typo"),
        (
            json.dumps({k: v for k, v in GOOD.items() if k != "evidence"}),
            "missing evidence",
        ),
        (json.dumps({**GOOD, "field": "species"}), "unknown field"),
        (json.dumps({**GOOD, "evidence": ""}), "not empty"),
        (json.dumps({**GOOD, "ncbi_taxid": None}), "ncbi_taxid must be a taxid"),
        (json.dumps({**GOOD, "ncbi_taxid": -5}), "ncbi_taxid must be a taxid"),
        (json.dumps({**GOOD, "ncbi_taxid": 2**64 - 1}), "ncbi_taxid must be a taxid"),
        (
            json.dumps(lineage_fix("AJ288899", AJ288899, "x") | {"ncbi_taxid": 1}),
            "a lineage fix has no ncbi_taxid",
        ),
        (json.dumps({**GOOD, "corrected": "Yersinia"}), "a genus and an epithet"),
        (
            json.dumps({**GOOD, "corrected": "Serratia rochesterensis"}),
            "a spelling fix keeps the genus",
        ),
        (json.dumps({**GOOD, "corrected": GOOD["original"]}), "are the same"),
    ],
)
def test_a_malformed_corrections_file_raises_naming_the_line(
    con, tmp_path, line, problem
):
    """A corrections file is data a person edits. A line that isn't a correction of
    the expected form fails the build, naming the line and what is wrong, rather than
    being skipped."""
    load(con, tmp_path, [("KJ606916", "Yersinia rochesterensi", YERSINIA)])
    path = tmp_path / "corrections.ndjson"
    path.write_text(json.dumps(TURDI) + "\n\n" + line + "\n")
    with pytest.raises(ValueError, match=rf"corrections\.ndjson: line 3: .*{problem}"):
        correct_ltp(con, str(path))


def test_blank_lines_are_skipped_whatever_their_whitespace(con, tmp_path):
    """A file edited elsewhere may have Windows line endings, or a blank line holding a
    tab. Blank lines are skipped, and the corrections still apply."""
    load(con, tmp_path, [("KJ606916", "Yersinia rochesterensi", YERSINIA)])
    path = tmp_path / "corrections.ndjson"
    path.write_bytes(
        ("\r\n\t\r\n" + json.dumps(GOOD) + "\r\n\u00a0\r\n").encode("utf-8")
    )
    correct_ltp(con, str(path))
    assert outcomes(con) == {"KJ606916": "applied"}


def test_a_refused_file_can_be_followed_by_another(con, tmp_path):
    """A file refused for two corrections of one record leaves no working table
    behind, so the same connection can then apply a good file."""
    load(con, tmp_path, [("KJ606916", "Yersinia rochesterensi", YERSINIA)])
    twice = write_corrections(tmp_path / "twice.ndjson", [GOOD, GOOD])
    with pytest.raises(ValueError, match="KJ606916"):
        correct_ltp(con, twice)
    correct_ltp(con, write_corrections(tmp_path / "good.ndjson", [GOOD]))
    assert outcomes(con) == {"KJ606916": "applied"}


def test_two_corrections_of_one_record_raise(con, tmp_path):
    """Each record has at most one correction, so their order never matters."""
    load(con, tmp_path, [("KJ606916", "Yersinia rochesterensi", YERSINIA)])
    path = write_corrections(tmp_path / "corrections.ndjson", [GOOD, TURDI, GOOD])
    with pytest.raises(ValueError, match="KJ606916 on lines 1, 3"):
        correct_ltp(con, path)


def test_a_missing_corrections_file_raises_naming_it(con, tmp_path):
    """A corrections file that can't be read fails, naming it."""
    load(con, tmp_path, [("KJ606916", "Yersinia rochesterensi", YERSINIA)])
    with pytest.raises(ValueError, match=r"absent\.ndjson"):
        correct_ltp(con, str(tmp_path / "absent.ndjson"))


# --- the packaged file -----------------------------------------------------------------


def test_the_packaged_corrections_are_well_formed(con, tmp_path):
    """miintax's own corrections: 14 spelling fixes, 12 renamings and 2 lineage fixes,
    each well formed and stating its evidence. On an LTP without their records, none
    applies."""
    load(con, tmp_path, [("A1", "Bacillus subtilis", "Bacteria;Bacillota")])
    correct_ltp(con, LTP_CORRECTIONS)
    kinds = con.execute(
        "SELECT kind, count(*) FROM ltp_corrections GROUP BY kind"
    ).fetchall()
    assert dict(kinds) == {"spelling": 14, "renaming": 12, "lineage": 2}
    assert set(outcomes(con).values()) == {"not in input"}
    records = [
        json.loads(line) for line in Path(LTP_CORRECTIONS).read_text().splitlines()
    ]
    assert all(record["evidence"] for record in records)


def test_the_packaged_corrections_ship_with_the_package():
    """The corrections are package data, so a built wheel has them; an editable
    install finds them either way."""
    pyproject = Path(__file__).parents[1] / "pyproject.toml"
    config = tomllib.loads(pyproject.read_text())
    assert "data/*.ndjson" in config["tool"]["setuptools"]["package-data"]["miintax"]
    assert Path(LTP_CORRECTIONS).is_file()
    assert Path(LTP_CORRECTIONS).parent.name == "data"


# --- the current name ------------------------------------------------------------------

NOCARDIOIDACEAE = (
    "Bacteria;Actinomycetota;Actinomycetes;Propionibacteriales;Nocardioidaceae;"
    "Nocardioides"
)


def forms(con):
    """ltp_name_forms as sorted (id, form, name, genus, ncbi_status, current)."""
    return sorted(
        con.execute(
            "SELECT id, form, name, genus, ncbi_status, current FROM ltp_name_forms"
        ).fetchall()
    )


@pytest.mark.parametrize(
    "species, lineage, ncbi, genus, rows",
    [
        # The binomial as written is NCBI's scientific name, and NCBI doesn't know the
        # lineage's form: LTP files Nocardiopsis alkaliphila under Nocardioides,
        # another order.
        (
            "Nocardiopsis alkaliphila",
            NOCARDIOIDACEAE,
            [(5, "Nocardiopsis alkaliphila", "scientific name", "species")],
            "Nocardiopsis",
            [
                (
                    "lineage",
                    "Nocardioides alkaliphila",
                    "Nocardioides",
                    "unknown",
                    False,
                ),
                (
                    "written",
                    "Nocardiopsis alkaliphila",
                    "Nocardiopsis",
                    "scientific name",
                    True,
                ),
            ],
        ),
        # The lineage's form is only a synonym of the binomial as written.
        (
            "Billgrantia bachuensis",
            HALOMONAS,
            NCBI,
            "Billgrantia",
            [
                ("lineage", "Halomonas bachuensis", "Halomonas", "other name", False),
                (
                    "written",
                    "Billgrantia bachuensis",
                    "Billgrantia",
                    "scientific name",
                    True,
                ),
            ],
        ),
        # Both forms are scientific names, of different species: the lineage stays.
        (
            "Nocardiopsis alkaliphila",
            NOCARDIOIDACEAE,
            [
                (5, "Nocardiopsis alkaliphila", "scientific name", "species"),
                (6, "Nocardioides alkaliphila", "scientific name", "species"),
            ],
            "Nocardioides",
            [
                (
                    "lineage",
                    "Nocardioides alkaliphila",
                    "Nocardioides",
                    "scientific name",
                    True,
                ),
                (
                    "written",
                    "Nocardiopsis alkaliphila",
                    "Nocardiopsis",
                    "scientific name",
                    False,
                ),
            ],
        ),
        # The lineage's form is the current one: LTP writes the old Borrelia turdi
        # under Borreliella.
        (
            "Borrelia turdi",
            BORRELIA.replace(";Borrelia", ";Borreliella"),
            NCBI,
            "Borreliella",
            [
                (
                    "lineage",
                    "Borreliella turdi",
                    "Borreliella",
                    "scientific name",
                    True,
                ),
                ("written", "Borrelia turdi", "Borrelia", "other name", False),
            ],
        ),
    ],
    ids=[
        "unknown lineage form",
        "synonym lineage form",
        "both scientific",
        "lineage current",
    ],
)
def test_ltps_genus_follows_the_written_binomial_where_only_it_is_current(
    con, tmp_path, species, lineage, ncbi, genus, rows
):
    """LTP gives a name two forms where its binomial's genus isn't its lineage's.
    Where NCBI's scientific name is the binomial as written and not the lineage's
    form, the lineage's genus is stale or misspelled, and the record takes the
    binomial's genus wherever LTP supplies its genus. LTP's lineage string is kept as
    written, and ltp_name_forms keeps both forms, NCBI's status of each and which is
    current."""
    load(con, tmp_path, [("A1", species, lineage)], ncbi=ncbi)
    miintax.corrections.follow_current_names(con)
    assert species_of(con, "A1")[0] == genus
    stored = con.execute("SELECT lineage FROM ltp_lineage").fetchone()[0]
    assert stored == f"{lineage};{species}"
    assert forms(con) == [("A1", *row) for row in rows]


def test_a_name_with_one_form_has_no_forms(con, tmp_path):
    """A binomial whose genus is its lineage's has one form, and nothing changes."""
    load(con, tmp_path, [("A1", "Yersinia rochesterensis", YERSINIA)])
    miintax.corrections.follow_current_names(con)
    assert species_of(con, "A1")[0] == "Yersinia"
    assert forms(con) == []


def test_a_build_keeps_ltp_name_forms(con, tmp_path):
    """build() follows the current names, and keeps ltp_name_forms; the tiny build's
    names have one form each."""
    build(con, **write_build_inputs(tmp_path))
    assert con.execute("SELECT count(*) FROM ltp_name_forms").fetchone() == (0,)


NOCARDIOPSACEAE = (
    "Bacteria;Actinomycetota;Actinomycetes;Streptosporangiales;Nocardiopsaceae;"
    "Nocardiopsis"
)


def test_a_record_following_its_current_name_takes_its_genus_ranks_above(con, tmp_path):
    """Where a record takes its binomial's genus, the ranks above the genus come with
    it: LTP's other records of Nocardiopsis all put it in Streptosporangiales and
    Nocardiopsaceae, so A1 doesn't stay in Nocardioides' order and family, where its
    secondary line would give Nocardiopsis a second parent. LTP's lineage string is
    kept as written."""
    ncbi = [(5, "Nocardiopsis alkaliphila", "scientific name", "species")]
    load(
        con,
        tmp_path,
        [
            ("A1", "Nocardiopsis alkaliphila", NOCARDIOIDACEAE),
            ("A2", "Nocardiopsis dassonvillei", NOCARDIOPSACEAE),
        ],
        ncbi=ncbi,
    )
    miintax.corrections.follow_current_names(con)
    got = con.execute(
        "SELECT lin['order'], lin['family'], lin['genus'], lineage FROM ltp_lineage "
        "WHERE id = 'A1'"
    ).fetchone()
    assert got == (
        "Streptosporangiales",
        "Nocardiopsaceae",
        "Nocardiopsis",
        f"{NOCARDIOIDACEAE};Nocardiopsis alkaliphila",
    )
