"""Prepare matched continuous and partitioned FASTQ inputs; never overwrite."""
import argparse,gzip,shutil,csv
from pathlib import Path
from semantic_qc import pairs

def prepare(out,reads):
    counts=[pairs(*reads[i:i+2]) for i in (0,2)]
    out.mkdir(parents=True,exist_ok=False)
    rows=[]
    for j in range(2):
        for k in range(2):
            src=Path(reads[2*j+k]); dst=out/f'p{j+1}_R{k+1}.fq'
            with (gzip.open if src.suffix=='.gz' else open)(src,'rb') as f,dst.open('wb') as g: shutil.copyfileobj(f,g)
        rows.append([f'p{j+1}',str((out/f'p{j+1}_R1.fq').resolve()),str((out/f'p{j+1}_R2.fq').resolve()),counts[j]])
    for k in (1,2):
        with (out/f'continuous_R{k}.fq').open('wb') as g:
            for j in (1,2):
                with (out/f'p{j}_R{k}.fq').open('rb') as f: shutil.copyfileobj(f,g)
    assert pairs(out/'continuous_R1.fq',out/'continuous_R2.fq')==sum(counts)
    rows.append(['continuous',str((out/'continuous_R1.fq').resolve()),str((out/'continuous_R2.fq').resolve()),sum(counts)])
    for name,rr in [('partitioned',rows[:2]),('continuous',rows[2:])]:
        with (out/f'{name}.tsv').open('w') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(['id','r1','r2','pairs']);w.writerows(rr)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('out',type=Path);p.add_argument('reads',nargs=4);a=p.parse_args();prepare(a.out,a.reads)
