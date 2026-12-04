"""Shared alignment task for Python and Nextflow; run in isolated directory."""
import os,re, argparse,subprocess as sp,json,time
from pathlib import Path
from semantic_qc import audit,pairs

def sample_id():
    value=os.environ.get("SP3_SAMPLE_ID", "SAMN10460900")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+",value): raise ValueError("Invalid sample ID")
    return value

def run(ref,r1,r2,n,out):
    if out.exists(): raise FileExistsError(out)
    start=time.monotonic(); assert pairs(r1,r2)==n
    sam=out.with_suffix('.sam'); tmp=out.with_suffix('.partial.bam')
    with sam.open('wb') as f:
        sp.run(['bwa','mem','-t','2','-K','10000000','-R',r'@RG\tID:SP3\tSM:'+sample_id(),str(ref),str(r1),str(r2)],stdout=f,check=True)
    sp.run(['samtools','view','-b','-o',str(tmp),str(sam)],check=True)
    qc=audit('samtools',tmp,n); tmp.rename(out); sam.unlink()
    out.with_suffix('.json').write_text(json.dumps({'qc':qc,'seconds':time.monotonic()-start},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('ref');p.add_argument('r1');p.add_argument('r2');p.add_argument('n',type=int);p.add_argument('out',type=Path);a=p.parse_args();run(a.ref,a.r1,a.r2,a.n,a.out)
