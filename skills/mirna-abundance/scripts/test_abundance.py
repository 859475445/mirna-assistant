import unittest
from abundance import *


class Checks(unittest.TestCase):
    def setUp(self):
        self.d = calculate()

    def test_input(self):
        self.assertEqual(self.d["sizes"].tolist(), [724, 745, 729, 747, 725, 739])
        self.assertEqual(
            self.d["counts"].sum(1).tolist(), [598, 614, 607, 620, 599, 607]
        )

    def test_mass(self):
        d = self.d
        for k in ("types", "lengths", "families", "bins"):
            np.testing.assert_allclose(d[k].sum(1), 100)
        np.testing.assert_allclose(d["rpm"].sum(1), 1e6)
        np.testing.assert_allclose(d["curve"][:, -1], 100)

    def test_cut(self):
        np.testing.assert_array_equal(
            detect(np.array([[1, 0, 3], [1, 1, 0], [0, 0, 3]]), 1, 2),
            [True, False, True],
        )

    def test_overlap(self):
        self.assertEqual(overlap(self.d["counts"], 1, 2), [0, 16, 0, 0])

    def test_no_silent_default(self):
        for k, v in [("reads", 0), ("rep", 4), ("top", 0), ("rank", "unknown")]:
            with self.assertRaises(ValueError):
                plan(**{k: v})

    def test_gate(self):
        with self.assertRaises(ValueError):
            guard(plan(), None)
        with self.assertRaises(ValueError):
            guard(plan(top=10), digest(plan()))

    def test_features(self):
        d = self.d
        np.testing.assert_allclose(d["first"].sum(-1), 100)
        np.testing.assert_allclose(d["position"].sum(-1), 100)
        self.assertEqual(d["members"].sum(), 16)

    def test_pca(self):
        d = self.d
        np.testing.assert_allclose(d["var"].sum(), 100)
        np.testing.assert_allclose(np.diag(d["corr"]), 1)

    def test_repro(self):
        np.testing.assert_array_equal(self.d["rpm"], calculate()["rpm"])


if __name__ == "__main__":
    unittest.main()
