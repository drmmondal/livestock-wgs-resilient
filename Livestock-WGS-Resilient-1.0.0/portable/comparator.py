"""Reconstructed Phase72G2 comparator; not authenticated original source."""
import argparse,csv,itertools,collections,heapq,tempfile
from contextlib import ExitStack
from pathlib import Path
BASE=set('ACGT')
def dna(s): return bool(s) and set(s)<=BASE
def number(s): return float(s) if s not in ('.','') else -1

def groups(path,chrom):
    with open(path) as f:
        prev=0
        def rows():
            for line in f:
                c,p,r,a,q,g,d,gq=line.rstrip('\n').split('\t')
                if c==chrom: yield int(p),(r.upper(),a.upper().split(','),number(q),g,number(d),number(gq))
        for p,rs in itertools.groupby(rows(),lambda x:x[0]):
            if p<=prev: raise ValueError('Unsorted positions')
            prev=p; yield p,[r for _,r in rs]
def called(r,depth=False):
    ref,alts,q,gt,dp,gq=r
    try:
        ix=[int(i) for i in gt.replace('|','/').split('/')]; alleles=[ref]+alts
        if len(ix)!=2 or min(ix)<0 or max(ix)>=len(alleles): return None
        g=tuple(sorted(alleles[i] for i in ix))
    except ValueError: return None
    if not all(map(dna,g)) or not 5<=dp<=40: return None
    hom=ix==[0,0]
    if not (depth and hom) and gq<20: return None
    if not hom and q<30: return None
    return g

def snp(r,depth):
    ref,alts,*_=r
    if len(ref)!=1 or not dna(ref) or not (alts==['.'] or len(alts)==1 and len(alts[0])==1 and dna(alts[0])): return None
    return called(r,depth)
def anchor_ref(rows):
    variants=[r for r in rows if r[1]!=['.']]
    return (variants or rows)[0][0]

def anchor(rows):
    variants=[r for r in rows if r[1]!=['.']]
    if len(variants)==1:
        r=variants[0]; g=called(r)
        if g is None or not dna(r[0]) or not all(map(dna,r[1])): return False,{}
        return True,{(r[0],a):g.count(a) for a in set(g) if a!=r[0] and len(a)!=len(r[0])}
    if not variants and len(rows)==1 and called(rows[0],True) is not None: return True,{}
    return False,{}
PAIRS=[(0,1),(1,2),(0,2)]
COUNTS='target_bases masked_bases joint_callable a_only_callable b_only_callable neither_callable genotype_agree genotype_disagree nonreference_joint_sites nonreference_genotype_agree heterozygote_union heterozygote_agree snp_allele_intersection snp_allele_union joint_indel_anchors indel_a_alleles indel_b_alleles indel_allele_intersection indel_allele_union indel_dosage_agree indel_a_outside_joint indel_b_outside_joint'.split()
def compare(paths,chrom,start,end):
    # Two passes: shared mask includes REF spans of non-SNP records, even upstream.
    mask=bytearray(end-start+1)
    for path in paths:
        for p,rs in groups(path,chrom):
            span=max([1 if len(rs)>1 else 0]+[len(r[0]) for r in rs if r[1]!=['.'] and (len(r[0])!=1 or any(len(a)!=1 or not dna(a) for a in r[1]))])
            lo=max(start,p); hi=min(end,p+span-1)
            if lo<=hi: mask[lo-start:hi-start+1]=b'\1'*(hi-lo+1)
    out={(i,j,d):collections.Counter({k:0 for k in COUNTS}) for i,j in PAIRS for d in (False,True)}
    for c in out.values(): c.update(target_bases=len(mask),masked_bases=sum(mask))
    def tagged(path,i):
        for p,rs in groups(path,chrom):
            if start<=p<=end: yield p,i,rs
    for p,entries in itertools.groupby(heapq.merge(*(tagged(path,i) for i,path in enumerate(paths))),lambda x:x[0]):
        rows=[[],[],[]]
        for _,i,rs in entries: rows[i]=rs
        anchors=list(map(anchor,rows))
        for i,j in PAIRS:
            ai,x=anchors[i]; aj,y=anchors[j]
            for d in (False,True):
                c=out[i,j,d]
                if ai and aj:
                    ra,rb=anchor_ref(rows[i]),anchor_ref(rows[j])
                    # Normalized indels may legitimately have unequal REF lengths.
                    if not (ra.startswith(rb) or rb.startswith(ra)):
                        raise ValueError(f"INDEL reference mismatch {chrom}:{p}: {ra}/{rb}")
                    c.update(joint_indel_anchors=1,indel_a_alleles=len(x),indel_b_alleles=len(y),indel_allele_intersection=len(x.keys()&y.keys()),indel_allele_union=len(x.keys()|y.keys()),indel_dosage_agree=sum(x[k]==y[k] for k in x.keys()&y.keys()))
                else: c.update(indel_a_outside_joint=len(x),indel_b_outside_joint=len(y))
                if mask[p-start]: continue
                a=snp(rows[i][0],d) if len(rows[i])==1 else None; b=snp(rows[j][0],d) if len(rows[j])==1 else None
                if a is None or b is None:
                    if a is not None: c['a_only_callable']+=1
                    if b is not None: c['b_only_callable']+=1
                    continue
                ra,rb=rows[i][0][0],rows[j][0][0]
                if ra!=rb: raise ValueError(f'Reference mismatch {chrom}:{p}')
                c['joint_callable']+=1; c['genotype_agree' if a==b else 'genotype_disagree']+=1
                x1=set(a)-{ra}; y1=set(b)-{rb}
                if x1 or y1: c.update(nonreference_joint_sites=1,nonreference_genotype_agree=int(a==b))
                if len(set(a))==2 or len(set(b))==2: c.update(heterozygote_union=1,heterozygote_agree=int(a==b))
                c.update(snp_allele_intersection=len(x1&y1),snp_allele_union=len(x1|y1))
    for c in out.values(): c['neither_callable']=c['target_bases']-sum(c[k] for k in ('masked_bases','joint_callable','a_only_callable','b_only_callable'))
    return out

def metrics(c):
    c=dict(c)
    for k,n,d in [('genotype_concordance','genotype_agree','joint_callable'),('nonreference_genotype_concordance','nonreference_genotype_agree','nonreference_joint_sites'),('heterozygote_concordance','heterozygote_agree','heterozygote_union'),('snp_jaccard','snp_allele_intersection','snp_allele_union'),('discordance_per_million','genotype_disagree','joint_callable'),('indel_jaccard','indel_allele_intersection','indel_allele_union'),('indel_dosage_concordance','indel_dosage_agree','indel_allele_intersection')]:
        c[k]=c[n]/c[d]*(1000000 if k=='discordance_per_million' else 1) if c[d] else None
    return c

def stage_windows(paths, windows, directory):
    """One sequential scan per distinct source; retain upstream REF overlaps.
    Temporary per-window files preserve source order and complete position groups.
    """
    by_chrom=collections.defaultdict(list)
    for chrom,start,end,w in windows: by_chrom[chrom].append((start,end,w))
    staged={}; scans=0
    for path in paths:
        key=Path(path).resolve()
        if key in staged: continue
        scans+=1
        dest={w:Path(directory)/f'{scans}_{i}.tsv' for i,(_,_,_,w) in enumerate(windows)}
        with ExitStack() as stack:
            outputs={w:stack.enter_context(p.open('w')) for w,p in dest.items()}
            with key.open() as f:
                seen=set(); previous_chrom=None; previous_pos=0
                for line in f:
                    c,p,r,*rest=line.rstrip('\n').split('\t')
                    p=int(p)
                    if c!=previous_chrom:
                        if c in seen: raise ValueError('Noncontiguous chromosome')
                        seen.add(c); previous_chrom=c; previous_pos=0
                    if p<previous_pos or p<1: raise ValueError('Unsorted positions')
                    previous_pos=p
                    for start,end,w in by_chrom.get(c,[]):
                        if p<=end and p+len(r)-1>=start: outputs[w].write(line)
        staged[key]=dest
    return {w:[staged[Path(p).resolve()][w] for p in paths] for _,_,_,w in windows},scans

def main():
    p=argparse.ArgumentParser(); p.add_argument('--arms',nargs=3,required=True); p.add_argument('--bed',required=True); p.add_argument('--out',required=True); a=p.parse_args(); out=Path(a.out); out.mkdir(exist_ok=False)
    rows=[]; totals=collections.defaultdict(collections.Counter)
    windows=[]
    for line in Path(a.bed).read_text().splitlines():
        chrom,s,e,w=line.split(); windows.append((chrom,int(s)+1,int(e),w))
    if len({w for _,_,_,w in windows})!=len(windows): raise ValueError('Duplicate window ID')
    if any(s<1 or e<s for _,s,e,_ in windows): raise ValueError('Invalid window')
    with tempfile.TemporaryDirectory(prefix='sp3a_',dir=out) as tmp:
        staged,scans=stage_windows(a.arms,windows,tmp)
        print(f'Distinct source scans: {scans}')
        for chrom,s,e,w in windows:
            results=compare(staged[w],chrom,s,e)
            for (i,j,d),c in results.items():
                key=('ABC'[i]+'_vs_'+'ABC'[j], 'depth_sensitivity' if d else 'strict'); totals[key].update(c); rows.append(dict(window=w,chromosome=chrom,comparison=key[0],endpoint=key[1],**metrics(c)))
    for name,rs in [('Phase72_Window_Results.csv',rows),('Phase72_Aggregated_Results.csv',[dict(comparison=k[0],endpoint=k[1],**metrics(c)) for k,c in totals.items()])]:
        with (out/name).open('w') as f: writer=csv.DictWriter(f,fieldnames=list(rs[0])); writer.writeheader(); writer.writerows(rs)
if __name__=='__main__': main()
