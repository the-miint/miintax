import unittest
import skbio
from pltax._tree import cache_nearest_tip


class TreeTests(unittest.TestCase):
    def test_cache_nearest_tip(self):
        t = skbio.TreeNode.read(
            ["(((A:0.1,B:0.2)C:0.3,(D:0.4)E:0.5)x:0.1,(F:0.6,G:0.7)H:0.8)root;"]
        )
        interest = set(["A", "D"])
        cache_nearest_tip(t, interest)

        self.assertEqual(t.id_and_distance, ("A", 0.5))
        self.assertEqual(t.find("C").id_and_distance, ("A", 0.1))
        self.assertEqual(t.find("A").id_and_distance, ("A", 0.0))
        self.assertEqual(t.find("B").id_and_distance, (None, 0.0))
        self.assertEqual(t.find("x").id_and_distance, ("A", 0.4))
        self.assertEqual(t.find("E").id_and_distance, ("D", 0.4))
        self.assertEqual(t.find("D").id_and_distance, ("D", 0.0))
        self.assertEqual(t.find("H").id_and_distance, (None, 0.0))
        self.assertEqual(t.find("F").id_and_distance, (None, 0.0))
        self.assertEqual(t.find("H").id_and_distance, (None, 0.0))


if __name__ == "__main__":
    unittest.main()
