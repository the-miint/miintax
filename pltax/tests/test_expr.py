import unittest

import polars as pl
import polars.testing as plt

from pltax._expr import (
    split_extract_lineage,
    lineage_to_struct,
    extract_label,
    extract_poly,
    remove_tag,
    add_tag,
    add_poly,
    get_genbank_organism_and_taxid,
    add_message,
    get_ncbi_taxid,
    get_polyphyletic_labels,
    struct_to_lineage,
    niceify_gtdb,
)
from pltax._constants import (
    LINEAGE_ORDERED,
    POLY_ORDERED,
    DOMAIN,
    PHYLUM,
    CLASS,
    ORDER,
    FAMILY,
    GENUS,
    SPECIES,
    POLY_INDEX_MAP,
    NORANK,
    RANKED,
    STRUCT,
    POLYLABEL,
    MESSAGES,
    MESSAGES_DTYPE,
    TAXID,
    TAXID_DTYPE,
    NCBI_TAXID_NOMATCH,
    NCBI_TAXID_AMBIGUOUS,
    NCBI_GENBANK_NO_ORGANISM,
    MSG_ERR_TAXID,
    Lineage,
    RANK,
    RANK_DTYPE,
    TAXON,
    TAXON_DTYPE,
    IS_POLY,
    IS_POLY_DTYPE,
)


class FrameTests(unittest.TestCase):
    def test_get_polyphyletic_labels(self):
        df = pl.DataFrame(
            [
                {
                    DOMAIN: "A",
                    POLY_INDEX_MAP[DOMAIN]: None,
                    PHYLUM: "B",
                    POLY_INDEX_MAP[PHYLUM]: None,
                    CLASS: "C",
                    POLY_INDEX_MAP[CLASS]: None,
                    ORDER: "D",
                    POLY_INDEX_MAP[ORDER]: None,
                    FAMILY: "E",
                    POLY_INDEX_MAP[FAMILY]: None,
                    GENUS: "F",
                    POLY_INDEX_MAP[GENUS]: None,
                    SPECIES: "G",
                    POLY_INDEX_MAP[SPECIES]: None,
                },
                {
                    DOMAIN: "A",
                    POLY_INDEX_MAP[DOMAIN]: None,
                    PHYLUM: "B",
                    POLY_INDEX_MAP[PHYLUM]: None,
                    CLASS: "C",
                    POLY_INDEX_MAP[CLASS]: None,
                    ORDER: "D",
                    POLY_INDEX_MAP[ORDER]: None,
                    FAMILY: "E",
                    POLY_INDEX_MAP[FAMILY]: None,
                    GENUS: "F",
                    POLY_INDEX_MAP[GENUS]: None,
                    SPECIES: "GX",
                    POLY_INDEX_MAP[SPECIES]: None,
                },
                {
                    DOMAIN: "A",
                    POLY_INDEX_MAP[DOMAIN]: None,
                    PHYLUM: "B",
                    POLY_INDEX_MAP[PHYLUM]: None,
                    CLASS: "C",
                    POLY_INDEX_MAP[CLASS]: None,
                    ORDER: "D",
                    POLY_INDEX_MAP[ORDER]: "P1",
                    FAMILY: "E",
                    POLY_INDEX_MAP[FAMILY]: None,
                    GENUS: "F",
                    POLY_INDEX_MAP[GENUS]: None,
                    SPECIES: "G",
                    POLY_INDEX_MAP[SPECIES]: None,
                },
            ],
            orient="row",
            schema=[(r, str) for r in LINEAGE_ORDERED]
            + [(r, str) for r in POLY_ORDERED],
        )
        df = df.select(pl.struct(pl.all()).alias(Lineage.gtdb.struct))
        obs = get_polyphyletic_labels(df, Lineage.gtdb).collect()
        exp = pl.DataFrame(
            [
                [DOMAIN, "A", False],
                [PHYLUM, "B", False],
                [CLASS, "C", False],
                [ORDER, "D", True],
                [FAMILY, "E", False],
                [GENUS, "F", False],
                [SPECIES, "F G", False],
                [SPECIES, "F GX", False],
            ],
            orient="row",
            schema=[(RANK, RANK_DTYPE), (TAXON, TAXON_DTYPE), (IS_POLY, IS_POLY_DTYPE)],
        )
        plt.assert_frame_equal(obs, exp, check_row_order=False)

    def test_add_message(self):
        # df = pl.DataFrame(
        #    [["a", pl.lit([])], "b", pl.lit([])],
        #    orient="row",
        #    schema=[("foo", str), (MESSAGES, MESSAGES_DTYPE)],
        # )
        df = pl.DataFrame(
            [
                [
                    "a",
                ],
                [
                    "b",
                ],
            ],
            orient="row",
            schema=[
                ("foo", str),
            ],
        )
        df = df.with_columns(pl.lit([]).alias(MESSAGES))

        obs_df = add_message(df, pl.col("foo") == "b", "bar").collect()
        obs = obs_df[MESSAGES]
        exp = pl.Series(
            MESSAGES,
            [
                [],
                [
                    "bar",
                ],
            ],
        )
        plt.assert_series_equal(obs, exp)

        obs_df = add_message(obs_df, pl.col("foo") == "b", "baz").collect()
        obs = obs_df[MESSAGES]
        exp = pl.Series(MESSAGES, [[], ["bar", "baz"]])
        plt.assert_series_equal(obs, exp)

        obs = df[MESSAGES]
        exp = pl.Series(MESSAGES, [[], []])
        plt.assert_series_equal(obs, exp)

    def test_get_ncbi_taxid(self):
        # note: "cip 107939 <type strain>" is arbitrary but is not unique
        # and maps to multiple IDs
        df = pl.DataFrame(
            [
                ["foo", "HOMO SAPIENS"],
                ["bar", "escherichia"],
                ["baz", "doesnotexist"],
                ["bing", "cip 107939 <type strain>"],
            ],
            orient="row",
            schema=[("A", str), ("B", str)],
        )
        obs_df = get_ncbi_taxid(df, "A", "B").collect()
        exp_data = pl.DataFrame(
            [
                ["foo", 9606],
                ["bar", 561],
                ["baz", NCBI_TAXID_NOMATCH],
                ["bing", NCBI_TAXID_AMBIGUOUS],
            ],
            orient="row",
            schema=[("A", str), (TAXID, TAXID_DTYPE)],
        )
        exp_df = df.join(exp_data, on="A")
        plt.assert_frame_equal(obs_df, exp_df, check_column_order=False)

    def test_get_ncbi_taxid_with_existing(self):
        # note: "cip 107939 <type strain>" is arbitrary but is not unique
        # and maps to multiple IDs
        df = pl.DataFrame(
            [
                ["foo", "HOMO SAPIENS", 9606],
                ["bar", "escherichia", 561],
                ["baz", "doesnotexist", 12345],
                ["bing", "cip 107939 <type strain>", None],
            ],
            orient="row",
            schema=[("A", str), ("B", str), (TAXID, TAXID_DTYPE)],
        )
        obs_df = get_ncbi_taxid(df, "A", "B").collect()
        exp_data = pl.DataFrame(
            [
                ["foo", 9606],
                ["bar", 561],
                ["baz", 12345],
                ["bing", NCBI_TAXID_AMBIGUOUS],
            ],
            orient="row",
            schema=[("A", str), (TAXID, TAXID_DTYPE)],
        )
        exp_df = df.select(["A", "B"]).join(exp_data, on="A")
        plt.assert_frame_equal(obs_df, exp_df, check_column_order=False)

    def test_get_genbank_organism_and_taxid(self):
        df = pl.DataFrame(
            [
                [
                    "AB681979",
                ],
                [
                    "EU014680",
                ],
                [
                    "doesnotexist",
                ],
            ],
            orient="row",
            schema=[
                ("A", str),
            ],
        )
        obs_df = get_genbank_organism_and_taxid(df, "A", "B")
        exp_data = pl.DataFrame(
            [
                ["AB681979", "Trabulsiella guamensis", 158852],
                ["EU014680", "Salmonella enterica subsp. indica", 59207],
                ["doesnotexist", NCBI_GENBANK_NO_ORGANISM, NCBI_TAXID_NOMATCH],
            ],
            orient="row",
            schema=[("A", str), ("B", str), (TAXID, TAXID_DTYPE)],
        )
        exp_df = df.join(exp_data, on="A").lazy()
        plt.assert_frame_equal(obs_df, exp_df, check_column_order=False)

    def test_get_genbank_organism_and_taxid_with_existing(self):
        df = pl.DataFrame(
            [
                ["AB681979", "no change", 158852],
                [
                    "EU014680",
                    "bad name",
                    None,
                ],
                ["doesnotexist", "bad but keeping", NCBI_TAXID_NOMATCH],
            ],
            orient="row",
            schema=[("A", str), ("B", str), (TAXID, TAXID_DTYPE)],
        )
        obs_df = get_genbank_organism_and_taxid(df, "A", "B")
        exp_df = pl.DataFrame(
            [
                ["AB681979", "no change", 158852, []],
                [
                    "EU014680",
                    "Salmonella enterica subsp. indica",
                    59207,
                    [MSG_ERR_TAXID],
                ],
                [
                    "doesnotexist",
                    NCBI_GENBANK_NO_ORGANISM,
                    NCBI_TAXID_NOMATCH,
                    [
                        MSG_ERR_TAXID,
                    ],
                ],
            ],
            orient="row",
            schema=[
                ("A", str),
                ("B", str),
                (TAXID, TAXID_DTYPE),
                (MESSAGES, MESSAGES_DTYPE),
            ],
        ).lazy()
        plt.assert_frame_equal(obs_df, exp_df, check_column_order=False)


class ExprTests(unittest.TestCase):
    def _make_test_frame(self, item, column, rank):
        df = pl.DataFrame(
            [
                item,
            ],
            orient="row",
            schema=[
                "%s_%s" % (column, rank),
            ],
        )
        return df

    def test_extract_label_general(self):
        col = "bar"
        rank = GENUS
        tests = [
            ("g__foo_ABC", "foo"),
            ("foo bar", None),
            ("", None),
            ("foo", "foo"),
        ]

        for in_, exp in tests:
            df = self._make_test_frame(in_, col, rank)
            expr = extract_label(col, rank)
            obs = df.with_columns(expr)[rank][0]
            self.assertEqual(obs, exp)

    def test_extract_label_species(self):
        col = "bar"
        rank = SPECIES
        tests = [
            ("foo bar", "bar"),
            ("", None),
            ("foo sp12345", "sp12345"),
            ("foo_A bar_B", "bar"),
            ("foo_A bar-B", "bar-B"),
        ]

        for in_, exp in tests:
            df = self._make_test_frame(in_, col, rank)
            expr = extract_label(col, rank)
            obs = df.with_columns(expr)[rank][0]
            self.assertEqual(obs, exp)

    def test_extract_poly_species(self):
        col = "bar"
        rank = SPECIES
        new_col = POLY_INDEX_MAP[rank]

        tests = [
            ("foo bar", None),
            ("foo_A bar", None),
            ("foo bar_A", "A"),
            ("foo_A bar_B", "B"),
            ("foo-A bar_B", "B"),
            ("foo_A bar-B", None),
            ("foo_ABC bar_XYZ", "XYZ"),
        ]

        for in_, exp in tests:
            df = self._make_test_frame(in_, col, rank)
            expr = extract_poly(col, rank)
            obs = df.with_columns(expr)[new_col][0]
            self.assertEqual(obs, exp)

    def test_extract_poly_general(self):
        col = "bar"
        rank = GENUS
        new_col = POLY_INDEX_MAP[rank]

        tests = [
            ("foo", None),
            ("foo bar", None),
            ("foo bar_A", None),
            ("foo_A", "A"),
            ("foo-A", None),
            ("foo_ABC", "ABC"),
            ("X_Z", "Z"),
        ]

        for in_, exp in tests:
            df = self._make_test_frame(in_, col, rank)
            expr = extract_poly(col, rank)
            obs = df.with_columns(expr)[new_col][0]
            self.assertEqual(obs, exp)

    def test_split_extract_lineage(self):
        col = "lineage_test"
        df = pl.DataFrame(
            ["a;b;c;d;e;f;g", "a;b;c;d", "a; b; c; d;e;f;g"],
            schema=[
                col,
            ],
            orient="row",
        )
        domain = df.with_columns(split_extract_lineage(col, LINEAGE_ORDERED[0]))
        phylum = df.with_columns(split_extract_lineage(col, LINEAGE_ORDERED[1]))
        klass = df.with_columns(split_extract_lineage(col, LINEAGE_ORDERED[2]))
        order = df.with_columns(split_extract_lineage(col, LINEAGE_ORDERED[3]))
        family = df.with_columns(split_extract_lineage(col, LINEAGE_ORDERED[4]))
        genus = df.with_columns(split_extract_lineage(col, LINEAGE_ORDERED[5]))
        species = df.with_columns(split_extract_lineage(col, LINEAGE_ORDERED[6]))

        self.assertEqual(
            domain[col + "_" + LINEAGE_ORDERED[0]].to_list(), ["a", "a", "a"]
        )
        self.assertEqual(
            phylum[col + "_" + LINEAGE_ORDERED[1]].to_list(), ["b", "b", "b"]
        )
        self.assertEqual(
            klass[col + "_" + LINEAGE_ORDERED[2]].to_list(), ["c", "c", "c"]
        )
        self.assertEqual(
            order[col + "_" + LINEAGE_ORDERED[3]].to_list(), ["d", "d", "d"]
        )
        self.assertEqual(
            family[col + "_" + LINEAGE_ORDERED[4]].to_list(), ["e", None, "e"]
        )
        self.assertEqual(
            genus[col + "_" + LINEAGE_ORDERED[5]].to_list(), ["f", None, "f"]
        )
        self.assertEqual(
            species[col + "_" + LINEAGE_ORDERED[6]].to_list(), ["g", None, "g"]
        )

    def test_struct_to_lineage(self):
        col = "lineage_test"
        df = pl.DataFrame(
            [
                "a;b;c;d_A;e;f_Y_123;g_Y_123 h_Z_4",
                "a;b_X;c;d",
                "a; p__b_Z; c; d;e;f;g",
                "d__Bacteria;p__Bacillota_A;c__Clostridia;o__Lachnospirales;f__Lachnospiraceae;g__RUG191;s__RUG191 sp905234525",
            ],
            schema=[
                col,
            ],
            orient="row",
        ).lazy()

        for rank in LINEAGE_ORDERED:
            df = df.with_columns(split_extract_lineage(col, rank))
        df = df.with_columns(lineage_to_struct(col)).collect()
        df = df.with_columns(struct_to_lineage(col + "_struct"))

        r1_obs, r2_obs, r3_obs, r4_obs = df[col + "_struct_serialized"].to_list()
        # NOTE: the genus in the species binomial is *corrected*
        r1_exp = "d__a; p__b; c__c; o__d_A; f__e; g__f_Y_123; s__f_Y_123 h_Z_4"
        r2_exp = "d__a; p__b_X; c__c; o__d; f__; g__; s__"
        r3_exp = "d__a; p__b_Z; c__c; o__d; f__e; g__f; s__"  # note "species" is lost as input wasn't binomial
        r4_exp = "d__Bacteria; p__Bacillota_A; c__Clostridia; o__Lachnospirales; f__Lachnospiraceae; g__RUG191; s__RUG191 sp905234525"

        self.assertEqual(r1_obs, r1_exp)
        self.assertEqual(r2_obs, r2_exp)
        self.assertEqual(r3_obs, r3_exp)
        self.assertEqual(r4_obs, r4_exp)

    def test_lineage_to_struct(self):
        col = "lineage_test"
        df = pl.DataFrame(
            [
                "a;b;c;d_A;e;f_Y_123;g_Y_123 h_Z_4",
                "a;b_X;c;d",
                "a; p__b_Z; c; d;e;f;g",
                "d__Bacteria;p__Bacillota_A;c__Clostridia;o__Lachnospirales;f__Lachnospiraceae;g__RUG191;s__RUG191 sp905234525",
            ],
            schema=[
                col,
            ],
            orient="row",
        ).lazy()

        for rank in LINEAGE_ORDERED:
            df = df.with_columns(split_extract_lineage(col, rank))
        df = df.with_columns(lineage_to_struct(col)).collect()

        r1, r2, r3, r4 = df[col + "_struct"].to_list()

        self.assertEqual(r1[LINEAGE_ORDERED[0]], "a")
        self.assertEqual(r1[LINEAGE_ORDERED[1]], "b")
        self.assertEqual(r1[LINEAGE_ORDERED[2]], "c")
        self.assertEqual(r1[LINEAGE_ORDERED[3]], "d")
        self.assertEqual(r1[LINEAGE_ORDERED[4]], "e")
        self.assertEqual(r1[LINEAGE_ORDERED[5]], "f")
        self.assertEqual(r1[LINEAGE_ORDERED[6]], "h")

        self.assertEqual(r1[POLY_ORDERED[0]], None)
        self.assertEqual(r1[POLY_ORDERED[1]], None)
        self.assertEqual(r1[POLY_ORDERED[2]], None)
        self.assertEqual(r1[POLY_ORDERED[3]], "A")
        self.assertEqual(r1[POLY_ORDERED[4]], None)
        self.assertEqual(r1[POLY_ORDERED[5]], "Y_123")
        self.assertEqual(r1[POLY_ORDERED[6]], "Z_4")

        self.assertEqual(r2[LINEAGE_ORDERED[0]], "a")
        self.assertEqual(r2[LINEAGE_ORDERED[1]], "b")
        self.assertEqual(r2[LINEAGE_ORDERED[2]], "c")
        self.assertEqual(r2[LINEAGE_ORDERED[3]], "d")
        self.assertEqual(r2[LINEAGE_ORDERED[4]], None)
        self.assertEqual(r2[LINEAGE_ORDERED[5]], None)
        self.assertEqual(r2[LINEAGE_ORDERED[6]], None)

        self.assertEqual(r2[POLY_ORDERED[0]], None)
        self.assertEqual(r2[POLY_ORDERED[1]], "X")
        self.assertEqual(r2[POLY_ORDERED[2]], None)
        self.assertEqual(r2[POLY_ORDERED[3]], None)
        self.assertEqual(r2[POLY_ORDERED[4]], None)
        self.assertEqual(r2[POLY_ORDERED[5]], None)
        self.assertEqual(r2[POLY_ORDERED[6]], None)

        self.assertEqual(r3[LINEAGE_ORDERED[0]], "a")
        self.assertEqual(r3[LINEAGE_ORDERED[1]], "b")
        self.assertEqual(r3[LINEAGE_ORDERED[2]], "c")
        self.assertEqual(r3[LINEAGE_ORDERED[3]], "d")
        self.assertEqual(r3[LINEAGE_ORDERED[4]], "e")
        self.assertEqual(r3[LINEAGE_ORDERED[5]], "f")
        self.assertEqual(r3[LINEAGE_ORDERED[6]], None)  # isn't a binomial

        self.assertEqual(r3[POLY_ORDERED[0]], None)
        self.assertEqual(r3[POLY_ORDERED[1]], "Z")
        self.assertEqual(r3[POLY_ORDERED[2]], None)
        self.assertEqual(r3[POLY_ORDERED[3]], None)
        self.assertEqual(r3[POLY_ORDERED[4]], None)
        self.assertEqual(r3[POLY_ORDERED[5]], None)
        self.assertEqual(r3[POLY_ORDERED[6]], None)

        self.assertEqual(r4[LINEAGE_ORDERED[0]], "Bacteria")
        self.assertEqual(r4[LINEAGE_ORDERED[1]], "Bacillota")
        self.assertEqual(r4[LINEAGE_ORDERED[2]], "Clostridia")
        self.assertEqual(r4[LINEAGE_ORDERED[3]], "Lachnospirales")
        self.assertEqual(r4[LINEAGE_ORDERED[4]], "Lachnospiraceae")
        self.assertEqual(r4[LINEAGE_ORDERED[5]], "RUG191")
        self.assertEqual(r4[LINEAGE_ORDERED[6]], "sp905234525")

        self.assertEqual(r4[POLY_ORDERED[0]], None)
        self.assertEqual(r4[POLY_ORDERED[1]], "A")
        self.assertEqual(r4[POLY_ORDERED[2]], None)
        self.assertEqual(r4[POLY_ORDERED[3]], None)
        self.assertEqual(r4[POLY_ORDERED[4]], None)
        self.assertEqual(r4[POLY_ORDERED[5]], None)
        self.assertEqual(r4[POLY_ORDERED[6]], None)

    def test_remove_tag(self):
        col = "ncbi"
        rank = SPECIES
        new_col = "_".join([col, rank, NORANK])

        tests = [
            ("s__foo bar", "foo bar"),
            ("s__", None),
            ("s__foo .bar baz", "foo .bar baz"),
            ("what", "what"),
            ("g__asd", "g__asd"),
            ("s__asd_B foo", "asd_B foo"),
        ]

        for in_, exp in tests:
            print(exp)
            df = self._make_test_frame(in_, col, rank)
            expr = remove_tag(col, rank)
            obs = df.with_columns(expr)[new_col][0]
            self.assertEqual(obs, exp)
            print("****")

    def test_niceify_gtdb(self):
        tests = pl.DataFrame(
            [
                [
                    "RS_GCF_002797325.1_NZ_KZ454938.1-_6",
                    "RS-GCF-002797325.1-NZ-KZ454938.1--6",
                ],
                [
                    "GB_GCA_002335735.1_NISM01000001.1-_3",
                    "GB-GCA-002335735.1-NISM01000001.1--3",
                ],
                ["foo-bar-baz", "foo-bar-baz"],
            ],
            orient="row",
            schema=[("test", str), ("exp", str)],
        )
        tests = tests.with_columns(niceify_gtdb("test").alias("obs"))
        plt.assert_series_equal(tests["obs"], tests["exp"], check_names=False)

    def test_add_tag(self):
        col = "bar"
        rank = GENUS
        new_col = "_".join([col, rank, RANKED])

        tests = [(None, None), ("foo", "g__foo"), ("foo_A", "g__foo_A")]
        for in_, exp in tests:
            df = self._make_test_frame(in_, col, rank)
            expr = add_tag(col, rank)
            obs = df.with_columns(expr)[new_col][0]
            self.assertEqual(obs, exp)

    def test_add_poly(self):
        col = "bar"
        struct_col = "_".join([col, STRUCT])
        rank_to_test = GENUS
        new_col = "_".join([rank_to_test, POLYLABEL])

        df = pl.DataFrame(
            ["a;b;c;d_A;e;f_Y_123;g_Y_123 h_Z_4", "a;b_X;c;d", "a; b; c; d;e;f;g"],
            schema=[
                col,
            ],
            orient="row",
        ).lazy()

        for rank in LINEAGE_ORDERED:
            df = df.with_columns(split_extract_lineage(col, rank))
        df = df.with_columns(lineage_to_struct(col)).collect()

        obs = df.with_columns(add_poly(struct_col, rank_to_test))[new_col]
        exp = pl.Series(["f_Y_123", None, "f"])
        for o, e in zip(obs, exp):
            self.assertEqual(o, e)


if __name__ == "__main__":
    unittest.main()
