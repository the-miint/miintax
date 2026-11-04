import unittest
import tempfile
import shutil
import pathlib
import json

import polars as pl
import polars.testing as plt
import skbio

from pltax._cache import _Cache


class CacheTests(unittest.TestCase):
    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp())
        self.cache_path = self.tmp / pathlib.Path("testing-cache")
        self.cache_path.mkdir(parents=True, exist_ok=True)
        self.cache = _Cache(self.cache_path)

        # note these are not within the cache, just in temp
        self.fake_jplace_path = self.tmp / pathlib.Path("fake_placements.jplace")
        self.fake_tsv_path = self.tmp / pathlib.Path("fake_tabular.tsv")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_exists(self):
        name = pathlib.Path("foobar")

        self.assertFalse(
            self.cache._exists(self.tmp / name, filetype=self.cache.FILETYPE_PARQUET)
        )
        pathlib.Path(
            self.cache_path / name.with_suffix(self.cache.FILEEXT_PARQUET)
        ).touch()
        self.assertTrue(
            self.cache._exists(self.tmp / name, filetype=self.cache.FILETYPE_PARQUET)
        )

        self.assertFalse(
            self.cache._exists(self.tmp / name, filetype=self.cache.FILETYPE_NEWICK)
        )
        pathlib.Path(
            self.cache_path / name.with_suffix(self.cache.FILEEXT_NEWICK)
        ).touch()
        self.assertTrue(
            self.cache._exists(self.tmp / name, filetype=self.cache.FILETYPE_NEWICK)
        )

    def test_make_cache_filename(self):
        name = "foobar"
        base = self.cache._base / pathlib.Path(name)

        exp = base.with_suffix(self.cache.FILEEXT_PARQUET)
        obs = self.cache._make_cache_filename(
            pathlib.Path(name), filetype=self.cache.FILETYPE_PARQUET
        )
        self.assertEqual(obs, exp)

        exp = base.with_suffix(self.cache.FILEEXT_NEWICK)
        obs = self.cache._make_cache_filename(
            pathlib.Path(name), filetype=self.cache.FILETYPE_NEWICK
        )
        self.assertEqual(obs, exp)

    def _fake_tsv(self):
        data = "\n".join(
            [
                "\t".join(["#a", "b", "c"]),
                "\t".join(["1", "2", "3"]),
                "\t".join(["4", "5", "a"]),
                "\t".join(["6", "7", "b"]),
                "",
            ]
        )
        with open(self.fake_tsv_path, "w") as fp:
            fp.write(data)

    def _fake_jplace(self):
        data = json.dumps(
            {
                "tree": "((a:1{1},b:2{2})c:3{3})root;",
                "placements": [
                    {
                        "n": [
                            "X",
                        ],
                        "p": [[1, 2, 3, 4, 5]],
                    },
                    {
                        "n": [
                            "Y",
                        ],
                        "p": [[2, 3, 4, 5, 6]],
                    },
                    {
                        "n": [
                            "Z",
                        ],
                        "p": [[3, 4, 5, 6, 7]],
                    },
                ],
                "fields": [
                    "edge_num",
                    "likelihood",
                    "like_weight_ratio",
                    "distal_length",
                    "pendant_length",
                ],
            }
        )

        with open(self.fake_jplace_path, "w") as fp:
            fp.write(data)

    def test_fetch(self):
        self._fake_tsv()
        self._fake_jplace()

        # first fetch would be remote, second would be local
        obs_df_a = self.cache.fetch(self.fake_tsv_path)
        self.assertIsInstance(obs_df_a, pl.LazyFrame)
        obs_df_b = self.cache.fetch(self.fake_tsv_path)
        plt.assert_frame_equal(obs_df_a, obs_df_b)

        obs_placement_df_a, obs_placement_tree_a = self.cache.fetch(
            self.fake_jplace_path
        )
        self.assertIsInstance(obs_placement_df_a, pl.LazyFrame)
        self.assertIsInstance(obs_placement_tree_a, skbio.TreeNode)
        obs_placement_df_b, obs_placement_tree_b = self.cache.fetch(
            self.fake_jplace_path
        )
        plt.assert_frame_equal(obs_placement_df_a, obs_placement_df_b)
        self.assertEqual(str(obs_placement_tree_a), str(obs_placement_tree_b))

    def test_fetch_jplace(self):
        # exercised in test_fetch
        pass

    def test_fetch_csvlike(self):
        # exercised in test_fetch
        pass

    def test_write(self):
        # exercised in test_fetch
        pass

    def test_read(self):
        # exercised in test_fetch
        pass


if __name__ == "__main__":
    unittest.main()
