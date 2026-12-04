import argparse,json,os,hashlib
from pathlib import Path
from run import HERE,EXPECTED,sha,finish,stage_windows,compare_fast,metrics
from verify import load

def atomic(p,obj):
 t=p.with_suffix('.tmp'); t.write_text(json.dumps(obj)); os.replace(t,p)
def main():
 p=argparse.ArgumentParser(); p.add_argument('--a',type=Path,required=True); p.add_argument('--b',type=Path,required=True); p.add_argument('--out',type=Path,required=True); p.add_argument('--limit',type=int,default=10); a=p.parse_args(); out=a.out; out.mkdir(exist_ok=True,parents=True)
 assert [sha(a.a),sha(a.b)]==EXPECTED
 windows=[(c,int(s)+1,int(e),w) for c,s,e,w in (l.split() for l in (HERE/'Phase72_Frozen_Windows.bed').read_text().splitlines())]
 signature={'inputs':EXPECTED,'code':{n:sha(HERE/n) for n in ['resume.py','run.py','fast.py','comparator.py','verify.py','Phase72_Frozen_Windows.bed']}}
 manifest=out/'stage.json'; stage=out/'stage'; stage.mkdir(exist_ok=True)
 if not manifest.exists():
  staged,_=stage_windows([a.a,a.b,a.b],windows,stage)
  atomic(manifest,{'signature':signature,'files':{f.name:sha(f) for f in stage.glob('*.tsv')}})
 m=json.loads(manifest.read_text()); assert m['signature']==signature; assert len(m['files'])==20
 for n,h in m['files'].items(): assert sha(stage/n)==h
 rows=[]; done=0
 for i,(c,s,e,w) in enumerate(windows):
  cp=out/(w+'.json'); paths=[stage/f'{j}_{i}.tsv' for j in (1,2,2)]
  if cp.exists():
   v=json.loads(cp.read_text()); assert v['signature']==signature; assert v['digest']==hashlib.sha256(json.dumps(v['rows'],sort_keys=True).encode()).hexdigest(); block=v['rows']
  elif done<a.limit:
   result=compare_fast(paths,c,s,e); block=[dict(window=w,chromosome=c,comparison='ABC'[j]+'_vs_'+'ABC'[k],endpoint='depth_sensitivity' if d else 'strict',**metrics(v)) for (j,k,d),v in result.items()]; atomic(cp,{'signature':signature,'rows':block,'digest':hashlib.sha256(json.dumps(block,sort_keys=True).encode()).hexdigest()}); done+=1; print(w,'computed',flush=True)
  else: continue
  rows.extend(block)
 if len(rows)==60: finish(rows,out)
 else: print(len(rows),'of 60 rows checkpointed',flush=True)
if __name__=='__main__': main()
