import unittest, tempfile, os
from pathlib import Path
from intake import *


class Checks(unittest.TestCase):
    def test_encoding(self):
        self.assertFalse(encoding_match("Illumina 1.5"))
        self.assertTrue(encoding_match("Sanger / Illumina 1.9"))

    def test_metrics(self):
        r = stats(b"@x\nACGTN\n+\n!5?II\n")
        self.assertEqual(
            (r["Q20_pct"], r["Q30_pct"], r["N_pct"], r["GC_pct"]), (80, 60, 20, 50)
        )

    def test_format(self):
        for x in [b"@a\nNC\n+\nI", b"@a\nAA\n-\nII", b""]:
            with self.assertRaises(ValueError):
                stats(x)

    def test_name(self):
        for x in ["", "  "]:
            with self.assertRaises(ValueError):
                project(x, "purpose", "demo")

    def test_recognize(self):
        self.assertEqual(classify(b"id,padj,log2fc\nx,0.03,2")["kind"], "differential")
        self.assertEqual(classify(b"x,y\n1,2")["kind"], "unknown")

    def test_independent(self):
        self.assertNotEqual(project("a", "b", "c")["id"], project("a", "b", "c")["id"])

    def test_approve(self):
        for h in ["", "old"]:
            with self.assertRaises(ValueError):
                confirm({"id": "a"}, h)

    def test_keep(self):
        self.assertEqual(stats(b"@a\nAC\n+\nII\n@b\nAC\n+\nII\n")["reads"], 2)


if __name__ == "__main__":
    unittest.main()
