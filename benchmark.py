"""Prospective benchmark; run with authenticated release and BWA/SAMtools installed."""
import argparse,csv,hashlib,json,os,random,shutil,subprocess as sp,sys,time
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('release',type=Path);p.add_argument('output',type=Path);p.add_argument('--pairs',type=int,default=20000);a=p.parse_args();root=a.release.resolve();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
for t in ['bwa','samtools']: assert shutil.which(t),t
sys.path.insert(0,str(root/'workflow'));from recovery_arm import sha;from semantic_qc import audit;from disk_concordance import compare
sp.run(['sha256sum','-c','SHA256SUMS.txt'],cwd=root,check=True,stdout=sp.DEVNULL)
env={**os.environ,'SP3_SAMPLE_ID':'BMC_SYNTHETIC'}
rng=random.Random(951);seq=''.join(rng.choices('ACGT',k=100000));ref=out/'ref.fa';ref.write_text('>synthetic\n'+seq+'\n');sp.run(['bwa','index',str(ref)],check=True)
manifest=out/'samples.tsv'
with manifest.open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['id','r1','r2','pairs'])
 for j in range(3):
  r1=out/f'p{j}_1.fq';r2=out/f'p{j}_2.fq'
  with r1.open('w') as x,r2.open('w') as y:
   for i in range(a.pairs):
    k=rng.randrange(len(seq)-400);s=seq[k:k+150];t=seq[k+250:k+400].translate(str.maketrans('ACGT','TGCA'))[::-1];name=f'p{j}_{i}'
    x.write(f'@{name}/1\n{s}\n+\n'+ 'I'*150+'\n');y.write(f'@{name}/2\n{t}\n+\n'+'I'*150+'\n')
  w.writerow([f'p{j}',r1,r2,a.pairs])
rows=[]
def run(dest,label,stop=False):
 cmd=[sys.executable,'-B',str(root/'workflow/recovery_arm.py'),str(manifest),str(ref),str(dest)]+(['--stop-after','1'] if stop else [])
 start=time.perf_counter();r=sp.run(cmd,env=env,check=True,capture_output=True,text=True);elapsed=time.perf_counter()-start;(out/f'{label}.log').write_text(r.stdout+r.stderr);return elapsed,r.stdout
for i in range(5):
 base=out/f'block{i}';base.mkdir();partial=base/'partial';initial,_=run(partial,f'{i}_initial',True)
 restored=base/'restored';restored.mkdir();
 start=time.perf_counter()
 for suffix in ['.bam','.checkpoint.json']: shutil.copy2(partial/('p0'+suffix),restored/('p0'+suffix))
 restore=time.perf_counter()-start
 shutil.rmtree(partial)
 arms=['fresh','recovery'];random.Random(i).shuffle(arms);times={}
 for arm in arms:
  dest=base/'fresh' if arm=='fresh' else restored;times[arm],log=run(dest,f'{i}_{arm}');assert ('REUSE p0' in log)==(arm=='recovery')
 paths=[]
 for dest in [base/'fresh',restored]:
  group=[]
  for j in range(3):
   bam=dest/f'p{j}.bam';audit('samtools',bam,a.pairs);sam=dest/f'p{j}.sam';sp.run(['samtools','view','-o',str(sam),str(bam)],check=True);group.append(sam)
  paths.append(group)
 c=compare(*paths,str(base));assert c['exact'] and c['nonempty']
 bam=restored/'p0.bam';h=[];q=[]
 for _ in range(5):
  t=time.perf_counter();sha(bam);h.append(time.perf_counter()-t);t=time.perf_counter();audit('samtools',bam,a.pairs);q.append(time.perf_counter()-t)
 rows.append(dict(block=i,order=arms,initial_s=initial,copy_s=restore,fresh_s=times['fresh'],recovery_s=times['recovery'],restart_total_s=initial+times['fresh'],recovery_total_s=initial+restore+times['recovery'],bam_bytes=bam.stat().st_size,hash_s=h,audit_s=q,canonical=c));(out/'results.json').write_text(json.dumps(rows,indent=2))
print('PASS: five matched blocks; simulated scratch loss, not VM loss')
