"""Disk-backed exact SAM multiset comparison. Requires GNU sort; input SAM files."""
import argparse, hashlib, itertools, json, os, subprocess, tempfile
from pathlib import Path

def canonical(paths, dest, memory):
    raw=dest.with_suffix('.raw')
    with raw.open('wb') as out:
        for path in paths:
            with open(path,'rb') as src:
                for line in src:
                    if line.startswith(b'@'): continue
                    f=line.rstrip(b'\r\n').split(b'\t')
                    if len(f)<11: raise ValueError('Malformed SAM record')
                    for i in (1,3,4): int(f[i])
                    out.write(b'\t'.join(f[:11]+sorted(f[11:]))+b'\n')
    subprocess.run(['sort','-S',memory,'--parallel=1','-T',str(dest.parent),'-o',str(dest),str(raw)],env={**os.environ,'LC_ALL':'C'},check=True)
    raw.unlink()

def compare(left,right,work=None,memory='64M'):
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        a,b=Path(tmp)/'a',Path(tmp)/'b'
        canonical(left,a,memory); canonical(right,b,memory)
        counts=dict(left_records=0,right_records=0,shared_records=0,left_only=0,right_only=0,discordant_read_names=0)
        ha,hb=hashlib.sha256(),hashlib.sha256(); last=None
        with a.open('rb') as fa,b.open('rb') as fb:
            x,y=fa.readline(),fb.readline()
            while x or y:
                if x and y and x==y:
                    counts['shared_records']+=1; ha.update(x); hb.update(y); x,y=fa.readline(),fb.readline(); continue
                if x and (not y or x<y):
                    r=x; counts['left_only']+=1; ha.update(x); x=fa.readline()
                else:
                    r=y; counts['right_only']+=1; hb.update(y); y=fb.readline()
                name=r.split(b'\t',1)[0]
                if name!=last: counts['discordant_read_names']+=1; last=name
        counts['left_records']=counts['shared_records']+counts['left_only']; counts['right_records']=counts['shared_records']+counts['right_only']
        return dict(counts,exact=not(counts['left_only'] or counts['right_only']),left_sha256=ha.hexdigest(),right_sha256=hb.hexdigest(),nonempty=bool(counts['left_records'] and counts['right_records']))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--left',nargs='+',required=True); p.add_argument('--right',nargs='+',required=True); p.add_argument('--work'); p.add_argument('--memory',default='64M'); a=p.parse_args(); print(json.dumps(compare(a.left,a.right,a.work,a.memory),indent=2))
