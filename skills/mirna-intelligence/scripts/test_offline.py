import contextlib, tempfile, unittest
from pathlib import Path
import chain

class Offline(unittest.TestCase):
    def test_portable(self):
        with tempfile.TemporaryDirectory() as td, contextlib.chdir(td):
            card=chain.init("fixture","tester","NAFLD",test=True,offline=True)
            self.assertTrue(card["offline"])
            with self.assertRaises(ValueError):
                chain.event("tester","revise",card["digest"],"test",{"engine":"live"})
            for i in range(1,6):
                card=chain.current()
                self.assertEqual((card["stage"],card["phase"]),(i,"plan"))
                card=chain.event("tester","approve",card["digest"],"test only")
                self.assertEqual(card["phase"],"review")
                for f in card["files"]:
                    self.assertTrue(Path(f).is_file(),f)
                if i==1:
                    with self.assertRaises(ValueError):
                        chain.event("tester","accept",card["digest"],"test")
                card=chain.event("tester","demo-only" if i==1 else "accept",card["digest"],"test only")
            self.assertEqual(card["phase"],"done")
            r=chain.state()["reports"]
            self.assertEqual([r[0]["clean"],r[1]["miRNAs"],r[2]["both_gene"],r[3]["terms"],r[3]["BH_below_005"],r[4]["matched"]],[4409,16,21,18,0,4])
