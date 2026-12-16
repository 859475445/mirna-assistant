import unittest, atlas as a
class Checks(unittest.TestCase):
 def test_bh(self):
  self.assertEqual([round(x,4) for x in a.bh([.04,.01,.03,1])],[.0533,.04,.0533,1])
 def test_tail(self):
  self.assertAlmostEqual(a.tail(5,2,2,2),.1)
 def test_counts(self):
  self.assertEqual([(len(a.calc(x)[0]),a.calc(x)[1][0]['n']) for x in ('both','union')],[(21,16),(46,18)])
 def test_full(self):
  self.assertTrue(all(t['q'] is None for t in a.calc('union')[1]))
 def test_zero(self):
  self.assertRaises(ValueError,a.calc,'both',['miR-15'])
 def test_missing(self):
  self.assertRaises(ValueError,a.calc,'both',['unknown'])
 def test_subset(self):
  self.assertEqual(len(a.calc('both',['miR-02'])[0]),3)
 def test_lock(self):
  self.assertNotEqual(a.plan('both',[],'demo'),a.plan('union',[],'demo'))
if __name__=='__main__':unittest.main()
