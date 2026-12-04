"""Prospective single-block experiment; never run in an existing output directory."""
import os, argparse,csv,json,shutil,subprocess as sp,sys,time,random
from pathlib import Path
from recovery_arm import sha
from disk_concordance import compare
BASE=Path(__file__).resolve().parent

def plan(seed):
    arms=['continuous','partitioned','resumed']; random.Random(seed).shuffle(arms); return arms

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('out',type=Path); p.add_argument('ref',type=Path); p.add_argument('reads',nargs=4); p.add_argument('--seed',type=int,required=True); p.add_argument('--region',nargs=3,metavar=('CONTIG','START','END')); p.add_argument('--sample-id',required=True); a=p.parse_args(); os.environ['SP3_SAMPLE_ID']=a.sample_id
    from task import sample_id
    sample_id()
    tools=['bwa','samtools','sort']+(['bcftools'] if a.region else [])
    for t in tools:
        if not shutil.which(t): raise RuntimeError('Missing executable: '+t)
    ref=a.ref.resolve(); reads=[str(Path(x).resolve()) for x in a.reads]; out=a.out.resolve(); out.mkdir(parents=True,exist_ok=False)
    def run(label,script,*args):
        start=time.monotonic()
        with (out/(label+'.log')).open('xb') as f: sp.run([sys.executable,str(BASE/script),*map(str,args)],stdout=f,stderr=sp.STDOUT,check=True)
        return time.monotonic()-start
    order=plan(a.seed); report={'sample_id':a.sample_id,'seed':a.seed,'order':order,'source_sha256':{x:sha(x) for x in reads},'software':{t:sha(shutil.which(t)) for t in tools},'timings_seconds':{},'interruption':'controlled boundary stop, not process or cloud failure'}
    report['timings_seconds']['prepare']=run('prepare','prepare.py',out/'inputs',*reads)
    for arm in order:
        mf=out/'inputs'/('continuous.tsv' if arm=='continuous' else 'partitioned.tsv'); args=(mf,ref,out/arm)
        if arm=='resumed':
            t=run('resumed_first','recovery_arm.py',*args,'--stop-after',1); u=run('resumed_second','recovery_arm.py',*args); report['timings_seconds'][arm]=[t,u]
        else: report['timings_seconds'][arm]=run(arm,'recovery_arm.py',*args)
    sams={}
    for arm in order:
        sams[arm]=[]; mf=out/'inputs'/('continuous.tsv' if arm=='continuous' else 'partitioned.tsv')
        with mf.open() as f:
            for row in csv.DictReader(f,delimiter='\t'):
                bam=out/arm/(row['id']+'.bam'); sam=bam.with_suffix('.comparison.sam')
                with sam.open('xb') as g: sp.run(['samtools','view','-h',str(bam)],stdout=g,check=True)
                sams[arm].append(sam)
    report['alignment']={x+'_'+y:compare(sams[x],sams[y],str(out)) for x,y in [('continuous','partitioned'),('partitioned','resumed'),('continuous','resumed')]}
    (out/'alignment_report.json').write_text(json.dumps(report,indent=2))
    if a.region: report['timings_seconds']['variant']=run('variant','variant_arm.py',out/'inputs',out/'continuous',out/'partitioned',out/'resumed',ref,*a.region,out/'variant')
    (out/'report.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__': main()
