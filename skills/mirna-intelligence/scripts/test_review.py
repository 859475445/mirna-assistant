import unittest, copy
from review import plan, execute, parse, samples


class Checks(unittest.TestCase):
    def setUp(self):
        self.p = plan("vesicle", "reviewer", {})

    def test_expected(self):
        r = execute(self.p, self.p["digest"], "reviewer")
        self.assertEqual(r["selected"], ["sim-02", "sim-01", "sim-05", "sim-04"])

    def test_switch(self):
        p = plan("leaf", "A", {"direction": "down", "keep": 2, "display": 1})
        self.assertEqual(len(execute(p, p["digest"], "A")["selected"]), 2)

    def test_approval(self):
        for d, a in [("", "reviewer"), (self.p["digest"], "other")]:
            with self.assertRaises(ValueError):
                execute(self.p, d, a)

    def test_changed(self):
        for k, v in [("alpha", 0.01), ("display", 1), ("sort", "effect")]:
            p = copy.deepcopy(self.p)
            p["params"][k] = v
            with self.assertRaises(ValueError):
                execute(p, self.p["digest"], "reviewer")

    def test_bad(self):
        for x in [
            {"cmd": "x"},
            {"alpha": 0},
            {"keep": True},
            {"alpha": float("nan")},
            {"display": 20},
            {"direction": "UP"},
        ]:
            with self.assertRaises(ValueError):
                plan("leaf", "A", x)

    def test_input(self):
        t = samples("vesicle").decode()
        for raw in [
            t + t.splitlines()[1] + "\n",
            t.replace("padj", "P"),
            t.replace("sim-01", ""),
            "bad",
            t.replace("0.003", "nan"),
        ]:
            with self.assertRaises(ValueError):
                parse("vesicle", raw)

    def test_path(self):
        p = plan("terms", "A", {"library": "KEGG", "display": 1})
        r = execute(p, p["digest"], "A")
        self.assertEqual(len(r["selected"]), 2)
        self.assertEqual(len(r["shown"]), 1)

    def test_empty(self):
        p = plan("leaf", "A", {"alpha": 1e-8})
        self.assertFalse(execute(p, p["digest"], "A")["selected"])

    def test_repeat(self):
        run = lambda: execute(self.p, self.p["digest"], "reviewer")
        self.assertEqual(run(), run())

    def test_boundary(self):
        p = plan("vesicle", "A", {"alpha": 0.003})
        self.assertEqual(execute(p, p["digest"], "A")["selected"], ["sim-02"])


if __name__ == "__main__":
    unittest.main()
