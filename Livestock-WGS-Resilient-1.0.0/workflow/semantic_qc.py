"""Semantic alignment checks; Python 3.11+, samtools for BAM audit."""
import gzip, subprocess
from pathlib import Path
from itertools import zip_longest

def records(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rb') as f:
        while True:
            h=f.readline()
            if not h: return
            s,p,q=(f.readline() for _ in range(3))
            if not (h.startswith(b'@') and p.startswith(b'+') and s.strip() and len(s.rstrip(b'\r\n'))==len(q.rstrip(b'\r\n'))):
                raise ValueError('Malformed FASTQ')
            name=h[1:].split()[0]
            yield name.removesuffix(b'/1').removesuffix(b'/2')

def pairs(a,b):
    n=0
    for x,y in zip_longest(records(a),records(b)):
        if x is None or y is None or x!=y: raise ValueError('Mate mismatch')
        n+=1
    if not n: raise ValueError('Empty FASTQ')
    return n

def validate_counts(total,primary,r1,r2,paired,invalid,n):
    if not (n>0 and total>=primary==2*n and r1==r2==n and paired==primary and invalid==0):
        raise ValueError('Alignment semantic count mismatch')
    return dict(total=total,primary=primary,read1=r1,read2=r2,paired=paired,invalid_mate_flags=invalid,expected_pairs=n)

def audit(st,bam,n):
    subprocess.run([st,'quickcheck',str(bam)],check=True)
    def count(*args):
        return int(subprocess.check_output([st,'view','-c',*args,str(bam)]))
    # Invalid primary mate flags: both set or neither set.
    return validate_counts(count(),count('-F','2304'),count('-f','64','-F','2304'),count('-f','128','-F','2304'),count('-f','1','-F','2304'),count('-f','192','-F','2304')+count('-F','2496'),n)
