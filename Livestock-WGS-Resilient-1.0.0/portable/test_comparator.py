import unittest,tempfile
from pathlib import Path
from comparator import compare,called,anchor
class Tests(unittest.TestCase):
 def test_quality(self):
    r=('A',['.'],-1,'0/0',10,-1); self.assertIsNone(called(r)); self.assertEqual(called(r,True),('A','A'))
    self.assertEqual(called(('A',['T'],30,'1|0',5,20)),('A','T'))
 def test_anchor(self):
    self.assertEqual(anchor([('AT',['A'],30,'1/1',10,20),('A',['.'],-1,'0/0',10,-1)]),(True,{('AT','A'):2}))
 def test_window(self):
    with tempfile.TemporaryDirectory() as t:
      p=Path(t)/'a'; p.write_text('c\t1\tAT\tA\t30\t1/1\t10\t20\nc\t2\tT\t.\t.\t0/0\t10\t.\nc\t3\tA\tT\t30\t0/1\t10\t20\nc\t4\tA\t.\t.\t0/0\t10\t.\nc\t5\tA\t.\t.\t0/0\t10\t.\nc\t5\tA\t.\t.\t0/0\t10\t.\n'); r=compare([p]*3,'c',2,6); self.assertEqual(r[0,1,False]['masked_bases'],2); self.assertEqual(r[0,1,False]['joint_callable'],1); self.assertEqual(r[0,1,True]['joint_callable'],2); self.assertEqual(r[0,1,True]['neither_callable'],1)

class EdgeTests(unittest.TestCase):
 def test_multiallelic(self):
    from comparator import snp
    r=('A',['C','G'],30,'1/2',10,20)
    self.assertIsNone(snp(r,False)); self.assertEqual(called(r),('C','G'))
 def test_missing(self):
    for gt in ['./.','0/.','1','0/2','-1/0']:
        self.assertIsNone(called(('A',['T'],30,gt,10,20)))
 def test_reference_mismatch(self):
    with tempfile.TemporaryDirectory() as t:
        a,b=[Path(t)/x for x in 'ab']; a.write_text('c\t1\tAT\tA\t30\t1/1\t10\t20\n'); b.write_text('c\t1\tAG\tA\t30\t1/1\t10\t20\n')
        with self.assertRaisesRegex(ValueError,'INDEL reference mismatch'): compare([a,b,b],'c',1,2)
 def test_compatible_prefix(self):
    with tempfile.TemporaryDirectory() as t:
        a,b=[Path(t)/x for x in 'ab']; a.write_text('c\t1\tAT\tA\t30\t1/1\t10\t20\n'); b.write_text('c\t1\tA\t.\t.\t0/0\t10\t.\n')
        self.assertEqual(compare([a,b,b],'c',1,2)[0,1,False]['joint_indel_anchors'],1)
 def test_staging_boundary_and_reuse(self):
    from comparator import stage_windows
    with tempfile.TemporaryDirectory() as t:
        a=Path(t)/'a'; a.write_text('c\t1\tATG\tA\t30\t1/1\t10\t20\nc\t2\tT\t.\t.\t0/0\t10\t.\nc\t3\tG\t.\t.\t0/0\t10\t.\nc\t4\tA\tT\t30\t0/1\t10\t20\nc\t4\tA\t.\t.\t0/0\t10\t.\n')
        windows=[('c',2,4,'w1'),('c',4,5,'w2')]; staged,n=stage_windows([a]*3,windows,t)
        self.assertEqual(n,1)
        for c,s,e,w in windows: self.assertEqual(compare([a]*3,c,s,e),compare(staged[w],c,s,e))
 def test_repeated_variants(self):
    r=('AT',['A'],30,'1/1',10,20); self.assertEqual(anchor([r,r]),(False,{}))
if __name__=='__main__': unittest.main()
