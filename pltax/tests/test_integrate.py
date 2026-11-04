import unittest
import skbio
import polars as pl
import polars.testing as plt
from rich import print

from pltax._integrate import ltp_into_gtdb_exact, ltp_into_gtdb_polyphyletic
from pltax._constants import Lineage, Accession, LINEAGE_ORDERED, STRUCT, MESSAGES
from pltax._expr import lineage_to_struct


def lineage_maker(lineages, lineage_base):
    df = (
        pl.DataFrame(
            lineages,
            orient="row",
            schema=[
                (Accession.greengenes2, str),
                *[(f"{lineage_base}_{r}", str) for r in LINEAGE_ORDERED],
            ],
        )
        .with_columns(
            pl.struct(pl.col(f"^{lineage_base}_.*$")).alias(
                getattr(lineage_base, STRUCT)
            )
        )
        .with_columns(lineage_to_struct(str(lineage_base)), pl.lit([]).alias(MESSAGES))
    )
    return df


class Mock:
    pass


class IntegrationTests(unittest.TestCase):
    def setUp(self):
        ltp_df = lineage_maker(
            [
                ["LA", "dA", "pA", "cA", "oA", "fA", "gA", "gA sA"],
                ["LB", "dA", "pB", "cB", "oB", "fB", "gB", "gB sB"],
                ["LC", "dA", "pB", "cB", "oB", "fB", "gC", "gC sC"],
                # no species match in gtdb
                ["LD", "dA", "pB", "cB", "oB", "fB", "gC", "gC sD"],
                # no family match in gtdb
                ["LE", "dA", "pB", "cB", "oB", "fX", "gX", "gX sX"],
            ],
            Lineage.ltp,
        ).with_columns(pl.col(Accession.greengenes2).alias(Accession.ltp))

        self.ltp = Mock()
        self.ltp.df = ltp_df

        # for recovery, we expect pA -> pXA, and pB -> pXB
        gtdb_df = lineage_maker(
            [
                # exact match at species
                ["GA", "dA", "pXA", "cA", "oA", "fA", "gA", "gA sA"],
                # species binomial is polyphyletic, but species is not polyphyletic
                # so we should get exact match
                ["GB", "dA", "pXB", "cB", "oB", "fB", "gB_A", "gB_A sB"],
                # species is polyphyletic, so no exact match at species
                # but exact at genus
                ["GC", "dA", "pXB", "cB", "oB", "fB", "gC", "gC sC_A"],
                # sink for species mismatch check
                ["GD", "dA", "pXB", "cB", "oB", "fB", "gC", "gC sC_B"],
                ["GE", "dA", "pXB", "cB", "oB", "fB", "gC", "gC sC_C"],
            ],
            Lineage.gtdb,
        ).with_columns(pl.col(Accession.greengenes2).alias(Accession.gtdb))

        self.gtdb = Mock()
        self.gtdb.df = gtdb_df
        tree = (
            "("
            "(GA:0.1,LA:0.2):0.3,"
            "(GB:0.2,LB:0.1,GC:0.5):0.2,"
            "(GD:0.1,LC:0.2,GE:0.2):0.2,"
            "(LD:0.1,LE:0.1):0.1"
            ")root;"
        )
        tree = skbio.TreeNode.read([tree])
        self.placements = Mock()
        self.placements.tree = tree

    def test_ltp_into_gtdb_polyphyletic_sink_LC_to_GE(self):
        self.placements.tree.find("GD").length = 1.0
        #print(self.ltp.df['accession_ltp', 'lineage_ltp_species'])
        #print(self.gtdb.df['accession_gtdb', 'lineage_gtdb_species'])
        ltp_into_gtdb_exact(self.ltp, self.gtdb)
        ltp_into_gtdb_polyphyletic(self.ltp, self.gtdb, self.placements)


        exp = lineage_maker(
            [
                ["LA", "dA", "pXA", "cA", "oA", "fA", "gA", "gA sA"],
                ["LB", "dA", "pXB", "cB", "oB", "fB", "gB_A", "gB_A sB"],
                ["LC", "dA", "pXB", "cB", "oB", "fB", "gC", "gC sC_B"],
                ["LD", "dA", "pXB", "cB", "oB", "fB", "gC", None],
                ["LE", "dA", "pXB", "cB", "oB", None, None, None],
            ],
            Lineage.greengenes2,
        )

        check = exp.join(self.ltp.df, on=Accession.greengenes2, how="left")
        for acc, exp_struct, obs_struct in check.select(
            [
                Accession.greengenes2,
                Lineage.greengenes2.struct,
                Lineage.greengenes2.struct + "_right",
            ]
        ).iter_rows():
            self.assertEqual(obs_struct, exp_struct)

    def test_ltp_into_gtdb_polyphyletic_sink_LC_to_GD(self):
        self.placements.tree.find("GD").length = 0.01
        ltp_into_gtdb_exact(self.ltp, self.gtdb)
        ltp_into_gtdb_polyphyletic(self.ltp, self.gtdb, self.placements)

        exp = lineage_maker(
            [
                ["LA", "dA", "pXA", "cA", "oA", "fA", "gA", "gA sA"],
                ["LB", "dA", "pXB", "cB", "oB", "fB", "gB_A", "gB_A sB"],
                ["LC", "dA", "pXB", "cB", "oB", "fB", "gC", "gC sC_B"],
                ["LD", "dA", "pXB", "cB", "oB", "fB", "gC", None],
                ["LE", "dA", "pXB", "cB", "oB", None, None, None],
            ],
            Lineage.greengenes2,
        )

        check = exp.join(self.ltp.df, on=Accession.greengenes2, how="left")
        for acc, exp_struct, obs_struct in check.select(
            [
                Accession.greengenes2,
                Lineage.greengenes2.struct,
                Lineage.greengenes2.struct + "_right",
            ]
        ).iter_rows():
            self.assertEqual(obs_struct, exp_struct)

    def test_ltp_into_gtdb_exact(self):
        ltp_into_gtdb_exact(self.ltp, self.gtdb)
        exp = lineage_maker(
            [
                ["LA", "dA", "pXA", "cA", "oA", "fA", "gA", "gA sA"],
                ["LB", "dA", "pXB", "cB", "oB", "fB", "gB_A", "gB_A sB"],
                ["LC", "dA", "pXB", "cB", "oB", "fB", "gC", None],
                ["LD", "dA", "pXB", "cB", "oB", "fB", "gC", None],
                ["LE", "dA", "pXB", "cB", "oB", None, None, None],
            ],
            Lineage.greengenes2,
        )
        # blend result
        # exp = lineage_maker(
        # [
        # ["LA", "dA", "pXA", "cA", "oA", "fA", "gA", "gA sA"],
        # ["LB", "dA", "pXB", "cB", "oB", "fB", "gB_A", "gB_A sB"],
        # ["LC", "dA", "pXB", "cB", "oB", "fB", "gC", None],
        # ["LD", "dA", "pXB", "cB", "oB", "fB", "gC", "gC sD"],
        # ["LE", "dA", "pXB", "cB", "oB", "fX", "gX", "gX sX"],
        # ],
        # Lineage.greengenes2,
        # )
        check = exp.join(self.ltp.df, on=Accession.greengenes2, how="left")
        for acc, exp_struct, obs_struct in check.select(
            [
                Accession.greengenes2,
                Lineage.greengenes2.struct,
                Lineage.greengenes2.struct + "_right",
            ]
        ).iter_rows():
            self.assertEqual(obs_struct, exp_struct)


if __name__ == "__main__":
    unittest.main()
