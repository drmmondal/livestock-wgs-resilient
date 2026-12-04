"""Portable dataset-specific validation; inputs must be original normalized TSVs."""
import argparse, collections, csv, hashlib, json, tempfile
from pathlib import Path
from comparator import stage_windows, metrics, COUNTS
from fast import compare_fast
from verify import verify
HERE=Path(__file__).resolve().parent
EXPECTED=['2043f02a15eff934ccaf260a4dbd4db21c232ce3410c1132759f1f4aef2bdf9f','85fa67e1e915fae0f8dc4254aeeb3d654215ea97167cf7f5cc436a6780600dd4']
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''): h.update(b)
 return h.hexdigest()
def write(out,rows,expected):
 with expected.open() as f: fields=next(csv.reader(f))
 with out.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)
def finish(rows,out):
 totals=collections.defaultdict(collections.Counter)
 for row in rows: totals[row['comparison'],row['endpoint']].update({k:row[k] for k in COUNTS})
 for name,rs in [('Phase72_Window_Results.csv',rows),('Phase72_Aggregated_Results.csv',[dict(comparison=k[0],endpoint=k[1],**metrics(c)) for k,c in totals.items()])]: write(out/name,rs,HERE/name)
 verify(HERE,out)
def main():
 p=argparse.ArgumentParser(); p.add_argument('--a',type=Path); p.add_argument('--b',type=Path); p.add_argument('--saved',type=Path); p.add_argument('--out',type=Path,required=True); a=p.parse_args()
 if bool(a.saved)==bool(a.a or a.b) or (not a.saved and not(a.a and a.b)): p.error('provide --saved OR both --a and --b')
 a.out.mkdir(parents=True,exist_ok=False); rows=[]
 windows=[(c,int(s)+1,int(e),w) for c,s,e,w in (l.split() for l in (HERE/'Phase72_Frozen_Windows.bed').read_text().splitlines())]
 if a.saved:
  for c,s,e,w in windows: rows.extend(json.loads((a.saved/(w+'.json')).read_text()))
 else:
  if [sha(a.a),sha(a.b)]!=EXPECTED: raise ValueError('Input fingerprint mismatch')
  with tempfile.TemporaryDirectory(dir=a.out) as t:
   staged,_=stage_windows([a.a,a.b,a.b],windows,t)
   for c,s,e,w in windows:
    result=compare_fast(staged[w],c,s,e)
    block=[dict(window=w,chromosome=c,comparison='ABC'[i]+'_vs_'+'ABC'[j],endpoint='depth_sensitivity' if d else 'strict',**metrics(v)) for (i,j,d),v in result.items()]
    (a.out/(w+'.json')).write_text(json.dumps(block)); rows.extend(block)
 finish(rows,a.out)
 print('PASS: '+('saved-output audit' if a.saved else 'original-input reproduction'))
if __name__=='__main__': main()
