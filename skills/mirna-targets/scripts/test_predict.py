import unittest
from predict import *


class Test(unittest.TestCase):
    def test_input(self):
        q, t = select("observed", "full", "all", None, [])
        self.assertEqual(
            (len(q), len(t), len(set(x["gene"] for x in t.values()))), (16, 24, 18)
        )

    def test_sub(self):
        q, t = select("panel", "primary", "E", 2, [])
        self.assertEqual(list(q), ["miR-01", "miR-03"])
        self.assertEqual(len(t), 18)

    def test_bad(self):
        for args in [
            ("bad", "full", "all", None, []),
            ("observed", "xx", "all", None, []),
            ("observed", "full", "all", None, ["z"]),
            ("panel", "full", "T", 3, ["miR-01"]),
        ]:
            with self.assertRaises(ValueError):
                select(*args)

    def test_gate(self):
        p = {"a": 1}
        h = digest(p)
        with self.assertRaises(ValueError):
            guard(p, "")
        with self.assertRaises(ValueError):
            guard({"a": 2}, h)

    def test_overlap(self):
        self.assertTrue(overlaps((4, 7), (7, 12)))
        self.assertFalse(overlaps((4, 7), (8, 12)))

    def test_invalid_output(self):
        q, t = select("observed", "full", "all", None, [])
        with self.assertRaises(ValueError):
            parse("rnahybrid", "broken", q, t)


if __name__ == "__main__":
    unittest.main()
