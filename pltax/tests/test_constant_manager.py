import unittest
from pltax._constant_manager import Constant


class literalTests(unittest.TestCase):
    def test_simple(self):
        class foo(Constant):
            pass

        r = foo(("species", "genus", "family"))
        self.assertEqual(r.species, "foo_species")
        self.assertEqual(r.genus, "foo_genus")
        self.assertEqual(r.family, "foo_family")
        self.assertEqual(r.name, "foo")

    def test_nested(self):
        class resource1(Constant):
            pass

        class resource2(Constant):
            pass

        class lineage(Constant):
            pass

        ranks = ("species", "genus", "family")
        r1 = resource1(ranks)
        r2 = resource2(ranks)
        grouped = lineage((r1, r2))

        self.assertEqual(grouped.name, "lineage")
        self.assertEqual(r1.name, "resource1")
        self.assertEqual(r2.name, "resource2")
        self.assertEqual(grouped.resource1.name, "lineage_resource1")
        self.assertEqual(grouped.resource2.name, "lineage_resource2")

        self.assertEqual(grouped.resource1.species, "lineage_resource1_species")
        self.assertEqual(grouped.resource2.species, "lineage_resource2_species")

        self.assertEqual(grouped.resource1.genus, "lineage_resource1_genus")
        self.assertEqual(grouped.resource2.genus, "lineage_resource2_genus")

        self.assertEqual(grouped.resource1.family, "lineage_resource1_family")
        self.assertEqual(grouped.resource2.family, "lineage_resource2_family")

    def test_multiple_nest(self):
        class a(Constant):
            pass

        class b(Constant):
            pass

        class c(Constant):
            pass

        class d(Constant):
            pass

        a_ = a(("foo1",))
        b_ = b(("bar2", a_))
        c_ = c(("baz3", b_))
        d_ = d(("foobar4", c_))

        self.assertEqual(a_.name, "a")

        self.assertEqual(b_.name, "b")
        self.assertEqual(b_.a.name, "b_a")

        self.assertEqual(c_.name, "c")
        self.assertEqual(c_.b.name, "c_b")
        self.assertEqual(c_.b.a.name, "c_b_a")

        self.assertEqual(d_.name, "d")
        self.assertEqual(d_.c.name, "d_c")
        self.assertEqual(d_.c.b.name, "d_c_b")
        self.assertEqual(d_.c.b.a.name, "d_c_b_a")

        self.assertEqual(c_.baz3, "c_baz3")
        self.assertEqual(c_.b.bar2, "c_b_bar2")
        self.assertEqual(c_.b.a.foo1, "c_b_a_foo1")

    def test_undefined_types(self):
        class foo(Constant):
            pass

        r = foo(("a", "b"))
        self.assertEqual(r.a, "foo_a")
        self.assertEqual(r.b, "foo_b")
        self.assertEqual(r.a_dtype, str)
        self.assertEqual(r.b_dtype, str)

    def test_defined_types(self):
        class foo(Constant):
            pass

        r = foo({"a": int, "b": float})
        self.assertEqual(r.a, "foo_a")
        self.assertEqual(r.b, "foo_b")
        self.assertEqual(r.a_dtype, int)
        self.assertEqual(r.b_dtype, float)

    def test_defined_types_nested(self):
        class inner(Constant):
            pass

        class outer(Constant):
            pass

        inner_ = inner({"a": int, "b": object})
        outer_ = outer(({"c": float, "d": int}, inner_))

        self.assertEqual(outer_.inner.a, "outer_inner_a")
        self.assertEqual(outer_.inner.b, "outer_inner_b")
        self.assertEqual(outer_.inner.a_dtype, int)
        self.assertEqual(outer_.inner.b_dtype, object)
        self.assertEqual(outer_.c, "outer_c")
        self.assertEqual(outer_.c_dtype, float)
        self.assertEqual(outer_.d, "outer_d")
        self.assertEqual(outer_.d_dtype, int)


if __name__ == "__main__":
    unittest.main()
