import tempfile, unittest, csv
from pathlib import Path
from prepare import prepare
from semantic_qc import pairs, validate_counts
from disk_concordance import compare
from recovery_arm import valid, atomic, sha
class Smoke(unittest.TestCase):
 def test_prepare(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d); reads=[]
   for i in range(2):
    for j in (1,2):
     f=p/f'{i}_{j}.fq'; f.write_text(f'@read{i}/{j}\nACGT\n+\nIIII\n'); reads.append(f)
   prepare(p/'inputs',reads)
   self.assertEqual(pairs(p/'inputs/continuous_R1.fq',p/'inputs/continuous_R2.fq'),2)
 def test_counts(self):
  self.assertEqual(validate_counts(2,2,1,1,2,0,1)['primary'],2)
  with self.assertRaises(ValueError): validate_counts(0,0,0,0,0,0,1)
 def test_canonical(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d); a=p/'a.sam'; b=p/'b.sam'; r='r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII'
   a.write_text(r+'\tNM:i:0\tAS:i:4\n'); b.write_text(r+'\tAS:i:4\tNM:i:0\n'); self.assertTrue(compare([a],[b])['exact'])
   b.write_text(r.replace('60','50')+'\n'); self.assertFalse(compare([a],[b])['exact'])
 def test_checkpoint(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d); b=p/'a.bam'; c=p/'a.json'; b.write_bytes(b'fixture'); qc={'n':1}; s={'fixture':True}; atomic(c,{'settings':s,'bam_sha256':sha(b),'qc':qc}); check=lambda *args:qc
   self.assertTrue(valid(b,c,s,1,check)); b.write_bytes(b'changed'); self.assertFalse(valid(b,c,s,1,check))
