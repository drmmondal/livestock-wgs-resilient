"""Matched task recovery; local POSIX lock, atomic checkpoint publication."""
from task import sample_id
import argparse,csv,hashlib,json,os,shutil,subprocess,sys,time,fcntl
from pathlib import Path
from semantic_qc import audit

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(8<<20),b''): h.update(b)
    return h.hexdigest()

def atomic(p,obj):
    t=p.with_suffix('.tmp')
    with t.open('w') as f:
        json.dump(obj,f,indent=2); f.flush(); os.fsync(f.fileno())
    os.replace(t,p)

def valid(bam,ck,settings,n,check=audit):
    try:
        c=json.loads(ck.read_text())
        return c['settings']==settings and c['bam_sha256']==sha(bam) and check('samtools',bam,n)==c['qc']
    except (OSError,ValueError,KeyError,subprocess.SubprocessError): return False

def main():
    p=argparse.ArgumentParser();p.add_argument('samples',type=Path);p.add_argument('ref',type=Path);p.add_argument('out',type=Path);p.add_argument('--stop-after',type=int);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    with (a.out/'run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        rows=list(csv.DictReader(a.samples.open(),delimiter='\t'))
        ids=[r['id'] for r in rows]; assert len(set(ids))==len(ids) and all(x and Path(x).name==x and x not in ('.','..') for x in ids)
        base=Path(__file__).parent
        settings={'manifest':sha(a.samples),'sample_id':sample_id(),'reference':{s:sha(str(a.ref)+s) for s in ('','.amb','.ann','.bwt','.pac','.sa')},'software':{t:sha(shutil.which(t)) for t in ('bwa','samtools')},'code':{t:sha(base/t) for t in ('task.py','semantic_qc.py','recovery_arm.py')}}
        done=0
        for r in rows:
            n=int(r['pairs']); ident=r['id']; bam=a.out/(ident+'.bam'); ck=a.out/(ident+'.checkpoint.json'); s=dict(settings,inputs=[sha(r['r1']),sha(r['r2'])],pairs=n)
            if valid(bam,ck,s,n): print('REUSE',ident,flush=True); continue
            # Preserve incomplete or invalid artifacts rather than overwrite.
            quarantine=a.out/('quarantine_'+ident+'_'+str(time.time_ns()))
            for f in (bam,ck,bam.with_suffix('.json'),bam.with_suffix('.sam'),bam.with_suffix('.partial.bam')):
                if f.exists(): quarantine.mkdir(exist_ok=True); f.rename(quarantine/f.name)
            subprocess.run([sys.executable,str(base/'task.py'),str(a.ref),r['r1'],r['r2'],str(n),str(bam)],check=True)
            qc=audit('samtools',bam,n); atomic(ck,{'settings':s,'bam_sha256':sha(bam),'qc':qc}); done+=1
            print('COMMITTED',ident,flush=True)
            if a.stop_after is not None and done>=a.stop_after: return
if __name__=='__main__': main()
