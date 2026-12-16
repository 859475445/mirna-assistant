import unittest, tempfile, os
from pathlib import Path
import chain as c


class Check(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.old = Path.cwd()
        os.chdir(self.tmp.name)
        c.init("test", "demo", "NAFLD", False)

    def tearDown(self):
        os.chdir(self.old)
        self.tmp.cleanup()

    def send(self, op="approve", token="", actor="demo", **kw):
        return c.event(actor, op, token, "test", **kw)

    def test_no_approval(self):
        with self.assertRaises(ValueError):
            self.send()

    def test_other(self):
        with self.assertRaises(ValueError):
            self.send("show", actor="other")

    def test_hold(self):
        self.send("hold", c.current()["digest"])
        with self.assertRaises(ValueError):
            self.send(token=c.current()["digest"])
        self.send("resume", c.current()["digest"])
        self.assertEqual(c.current()["phase"], "plan")

    def test_reject(self):
        self.send("reject", c.current()["digest"])
        with self.assertRaises(ValueError):
            self.send(token=c.current()["digest"])

    def test_change(self):
        old = c.current()["digest"]
        self.send("revise", old, patch={"top": 5})
        with self.assertRaises(ValueError):
            self.send(token=old)

    def test_bad(self):
        with self.assertRaises(ValueError):
            self.send("revise", c.current()["digest"], patch={"top": 0})

    def test_cross(self):
        old = c.current()["digest"]
        os.mkdir("other")
        os.chdir("other")
        c.init("test", "demo", "NAFLD", False)
        with self.assertRaises(ValueError):
            self.send(token=old)

    def test_raw(self):
        f = Path("00/inputs/E1.fq")
        f.chmod(0o600)
        f.write_text("changed")
        with self.assertRaises(ValueError):
            self.send("show")

    def test_no_release(self):
        with self.assertRaises(ValueError):
            self.send("accept", c.current()["digest"])

    def test_failure(self):
        from unittest.mock import patch

        t = c.current()["digest"]
        with patch.object(c, "stage1", side_effect=RuntimeError("forced")):
            with self.assertRaises(RuntimeError):
                self.send(token=t)
        self.assertFalse(Path("01").exists())
        self.assertEqual(c.current()["phase"], "plan")
        with self.assertRaises(ValueError):
            self.send(token=t)

    def test_interruption(self):
        from unittest.mock import patch

        t = c.current()["digest"]
        with patch.object(c, "stage1", side_effect=KeyboardInterrupt()):
            with self.assertRaises(KeyboardInterrupt):
                self.send(token=t)
        self.assertEqual(c.current()["phase"], "running")
        self.send("recover", c.current()["digest"])
        self.assertEqual(c.current()["phase"], "plan")
        with self.assertRaises(ValueError):
            self.send(token=t)

    def test_missing_evidence(self):
        with self.assertRaises(ValueError):
            self.send("revise", c.current()["digest"], patch={"focus": ["no-evidence"]})


if __name__ == "__main__":
    unittest.main()
