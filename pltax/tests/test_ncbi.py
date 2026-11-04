import unittest

from pltax._ncbi import NcbiTaxonomy


class NcbiTests(unittest.TestCase):
    def test_id(self):
        self.assertEqual(
            NcbiTaxonomy.id("Bacteria"),

                2,
        )
        self.assertEqual(
            NcbiTaxonomy.id("bacteria"),
                2,
        )
        self.assertEqual(
            NcbiTaxonomy.id("Homo sapiens"),
                9606,
        )
        self.assertEqual(
            NcbiTaxonomy.id("homo sapiens"),
                9606,
        )
        self.assertEqual(NcbiTaxonomy.id("foobarbaz"), None)

    def test_name(self):
        self.assertEqual(NcbiTaxonomy.name(9606), "Homo sapiens")
        self.assertEqual(NcbiTaxonomy.name(2), "Bacteria")
        self.assertEqual(NcbiTaxonomy.name(123123123123123), None)

    def test_to_treenode(self):
        pass


if __name__ == "__main__":
    unittest.main()
