"""Prospective matched autosomal SNP comparison; requires samtools/bcftools."""
from task import sample_id
import argparse,csv,json,subprocess as sp,shutil,hashlib
from pathlib import Path
from callable_compare import compare
from recovery_arm import sha,valid
from semantic_qc import audit

def mask_tables(paths,outputs,chrom,start,end):
    # Union of reference spans of all non-SNP alleles, including insertion anchors.
    spans=[]
    for path in paths:
        with open(path) as f:
            for line in f:
                c,p,r,a,*_=line.rstrip('\n').split('\t'); p=int(p)
                if c!=chrom: raise ValueError('unexpected contig')
                if a!='.' and (len(r)!=1 or any(len(x)!=1 or x not in 'ACGT' for x in a.split(','))):
                    if any(x.startswith('<') or '[' in x or ']' in x or x=='*' for x in a.split(',')): raise ValueError('unsupported symbolic allele')
                    lo,hi=max(start,p),min(end,p+len(r)-1)
                    if lo<=hi: spans.append((lo,hi))
    merged=[]
    for lo,hi in sorted(spans):
        if merged and lo<=merged[-1][1]+1: merged[-1]=(merged[-1][0],max(hi,merged[-1][1]))
        else: merged.append((lo,hi))
    for src,dst in zip(paths,outputs):
        i=0; prev=0; last_kept=0
        with open(src) as f,open(dst,'w') as g:
            for line in f:
                p=int(line.split('\t',2)[1])
                if p<prev: raise ValueError('unsorted site')
                prev=p
                if not start<=p<=end: continue
                while i<len(merged) and merged[i][1]<p: i+=1
                if i==len(merged) or p<merged[i][0]:
                    if p<=last_kept: raise ValueError('duplicate unmasked site')
                    last_kept=p
                    g.write(line)
    return merged

def run(*args,stdout=None): sp.run(list(map(str,args)),check=True,stdout=stdout)
def verify_all_arms(prepared, continuous, partitioned, resumed, ref, check=valid):
    base=Path(__file__).parent
    common={'sample_id':sample_id(),'reference':{s:sha(str(ref)+s) for s in ('','.amb','.ann','.bwt','.pac','.sa')},'software':{t:sha(shutil.which(t)) for t in ('bwa','samtools')},'code':{t:sha(base/t) for t in ('task.py','semantic_qc.py','recovery_arm.py')}}
    provenance={}; verified={}; totals=[]
    for label,folder,manifest in [('A',continuous,'continuous.tsv'),('B',partitioned,'partitioned.tsv'),('C',resumed,'partitioned.tsv')]:
        mf=prepared/manifest
        with mf.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
        ids=[r['id'] for r in rows]
        if not ids or len(ids)!=len(set(ids)) or any(not x or Path(x).name!=x or x in ('.','..') for x in ids): raise ValueError('invalid manifest IDs')
        provenance[label]=[]; verified[label]=[]; total=0
        for r in rows:
            n=int(r['pairs']); total+=n; bam=folder/(r['id']+'.bam'); ck=folder/(r['id']+'.checkpoint.json')
            if n<=0: raise ValueError('invalid pair count')
            settings=dict(common,manifest=sha(mf),inputs=[sha(r['r1']),sha(r['r2'])],pairs=n)
            if not check(bam,ck,settings,n): raise ValueError('invalid checkpoint in arm '+label+': '+r['id'])
            c=json.loads(ck.read_text()); verified[label].append(bam)
            provenance[label].append({'bam':str(bam),'sha256':sha(bam),'checkpoint_sha256':sha(ck),'qc':c['qc'],'settings':settings})
        totals.append(total)
    if len(set(totals))!=1: raise ValueError('arm pair totals differ')
    return provenance,verified

def main():
    p=argparse.ArgumentParser(); p.add_argument('prepared',type=Path); p.add_argument('continuous',type=Path); p.add_argument('partitioned',type=Path); p.add_argument('resumed',type=Path); p.add_argument('ref',type=Path); p.add_argument('chrom'); p.add_argument('start',type=int); p.add_argument('end',type=int); p.add_argument('out',type=Path); a=p.parse_args()
    if not 1<=a.start<=a.end: raise ValueError('invalid interval')
    for t in ('samtools','bcftools','bwa'):
        if not shutil.which(t): raise RuntimeError('missing '+t)
    provenance, verified_bams = verify_all_arms(a.prepared, a.continuous, a.partitioned, a.resumed, a.ref)
    a.out.mkdir(parents=True,exist_ok=False); ref=a.out/'ref.fa'; shutil.copyfile(a.ref,ref); run('samtools','faidx',ref)
    tables=[]
    for label,bams in verified_bams.items():
        w=a.out/label; w.mkdir(); raw=w/'raw.bam'; name=w/'name.bam'; fix=w/'fix.bam'; coord=w/'coord.bam'; mark=w/'mark.bam'; pile=w/'pile.bcf'; calls=w/'calls.bcf'; norm=w/'norm.bcf'; table=w/'all.tsv'
        run('samtools','cat','-o',raw,*bams); run('samtools','sort','-n','-o',name,raw); run('samtools','fixmate','-m',name,fix); run('samtools','sort','-o',coord,fix); run('samtools','markdup',coord,mark); run('samtools','index',mark)
        # Whole contig calling ensures deletions starting before the interval are considered.
        run('bcftools','mpileup','-r',a.chrom,'-f',ref,'-q',20,'-Q',20,'-d',250,'-a','FORMAT/DP','-Ob','-o',pile,mark)
        run('bcftools','call','-m','--ploidy',2,'-f','GQ','-Ob','-o',calls,pile)
        run('bcftools','norm','-f',ref,'-Ob','-o',norm,calls)
        with table.open('w') as f: run('bcftools','query','-f',r'%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%DP\t%GQ]\n',norm,stdout=f)
        tables.append(table)
        for x in (raw,name,fix,coord,pile): x.unlink()
    outputs=[a.out/(x+'.masked.tsv') for x in 'ABC']; spans=mask_tables(tables,outputs,a.chrom,a.start,a.end); excluded=sum(hi-lo+1 for lo,hi in spans)
    results={}
    for i,j in [(0,1),(1,2),(0,2)]:
        r=compare(outputs[i],outputs[j],a.chrom,a.start,a.end); r['excluded_bases']=excluded; r['eligible_bases']=r['target_bases']-excluded; r['neither_callable']-=excluded; results['ABC'[i]+'ABC'[j]]=r
    (a.out/'report.json').write_text(json.dumps({'reference_sha256':sha(ref),'inputs':provenance,'mask':spans,'comparisons':results,'versions':{t:sp.check_output([t,'--version']).decode(errors='replace').splitlines()[0] for t in ('samtools','bcftools')}},indent=2))
if __name__=='__main__': main()
