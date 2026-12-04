"""Run a small real-tool integration test; synthetic data, not study replication."""
import os, sys, random, subprocess as sp, tempfile, shutil, json
from pathlib import Path
root=Path(__file__).resolve().parent
if not __debug__: raise RuntimeError('Do not disable assertions')
for tool in ('bwa','samtools','bcftools','sort'):
    if not shutil.which(tool): raise SystemExit('Missing executable: '+tool)
with tempfile.TemporaryDirectory(prefix='sp3a-') as tmp:
    d=Path(tmp); rng=random.Random(42); seq=''.join(rng.choices('ACGT',k=4000)); ref=d/'ref.fa'; ref.write_text('>chrSynthetic\n'+seq+'\n'); sp.run(['bwa','index',str(ref)],check=True)
    reads=[]
    for j in range(2):
        a,b=d/f'p{j}_R1.fq',d/f'p{j}_R2.fq'; reads.extend([a,b])
        with a.open('w') as f,b.open('w') as g:
            for i in range(200):
                p=rng.randrange(0,3700); r1=seq[p:p+100]; r2=seq[p+180:p+280].translate(str.maketrans('ACGT','TGCA'))[::-1]; name=f'p{j}_{i}'
                f.write(f'@{name}/1\n{r1}\n+\n'+ 'I'*100+'\n'); g.write(f'@{name}/2\n{r2}\n+\n'+'I'*100+'\n')
    out=d/'experiment'; sp.run([sys.executable,str(root/'workflow/experiment.py'),str(out),str(ref),*map(str,reads),'--seed','42','--sample-id','SYNTHETIC','--region','chrSynthetic','1','4000'],check=True)
    report=json.loads((out/'report.json').read_text()); bc=report['alignment']['partitioned_resumed']; assert bc['exact'] and bc['nonempty']; assert bc['left_records']>=800; assert 'REUSE p1' in (out/'resumed_second.log').read_text(); print(json.dumps(report,indent=2)); print((out/'variant/report.json').read_text()); print('SYNTHETIC INTEGRATION PASS')
