import unittest,copy
import evidence as e
class Tests(unittest.TestCase):
 def setUp(self):self.d,self.c=e.read();self.p=e.profile('NAFLD',[]);self.b=e.book()
 def run_case(self):return e.match(self.d,self.c,self.p,self.b)
 def test_all(self):self.assertEqual(len(self.run_case()['terms']),18)
 def test_freeze(self):
  a=copy.deepcopy(self.d);self.run_case();self.assertEqual(a,self.d)
 def test_partial(self):
  self.d['terms'].pop()
  with self.assertRaises(ValueError):self.run_case()
 def test_none(self):
  self.p=e.profile('',[]);self.assertFalse(self.run_case()['links'])
 def test_unknown(self):
  self.p=e.profile('unknown',[]);self.assertFalse(self.run_case()['links'])
 def test_no_evidence(self):
  self.b['groups'][0]['refs']=[]
  with self.assertRaises(ValueError):self.run_case()
 def test_focus(self):
  self.p=e.profile('非酒精性脂肪肝',['抗纤维化']);r=self.run_case()
  self.assertTrue(r['links']);self.assertFalse(any(x['hit'] for x in r['links']))
 def test_direction(self):
  x={l['id']:l['hit'] for l in self.run_case()['links']};self.assertTrue(x['GO:0006954']);self.assertFalse(x['GO:0050728'])
 def test_changed(self):
  a=self.run_case();self.p=e.profile('MASLD',['抗炎']);b=self.run_case()
  self.assertNotEqual(a['digest'],b['digest']);self.assertEqual(a['baseline'],b['baseline'])
 def test_no_false_effect(self):self.assertEqual(sum(x['q']<.05 for x in self.run_case()['terms']),0)
if __name__=='__main__':unittest.main()
