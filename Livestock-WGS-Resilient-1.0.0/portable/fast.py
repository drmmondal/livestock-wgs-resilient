import numpy as np
from comparator import *
def compare_fast(paths,chrom,start,end):
 n=end-start+1; mask=np.zeros(n,bool); data=[]
 for path in dict.fromkeys(paths):
  gt=np.zeros((2,n),np.uint8); ref=np.zeros(n,np.uint8); anch=np.zeros(n,bool); ind={}; ar={}
  for p,rs in groups(path,chrom):
   span=max([1 if len(rs)>1 else 0]+[len(r[0]) for r in rs if r[1]!=['.'] and (len(r[0])!=1 or any(len(a)!=1 or not dna(a) for a in r[1]))]); lo=max(start,p); hi=min(end,p+span-1)
   if lo<=hi: mask[lo-start:hi-start+1]=True
   if not start<=p<=end: continue
   k=p-start
   if len(rs)==1:
    r=rs[0]; g=snp(r,True)
    if g:
     code=(1+'ACGT'.index(g[0]))*5+1+'ACGT'.index(g[1]); gt[1,k]=code; ref[k]=1+'ACGT'.index(r[0]); gt[0,k]=code if r[5]>=20 else 0
   ok,x=anchor(rs); anch[k]=ok
   if x: ind[k]=x
   if ok and len(anchor_ref(rs))>1: ar[k]=anchor_ref(rs)
  data.append((gt,ref,anch,ind,ar))
 data=[data[list(dict.fromkeys(paths)).index(p)] for p in paths]; out={}
 for i,j in PAIRS:
  a,ra,aa,x,ar=data[i]; b,rb,ab,y,br=data[j]; joint=aa&ab
  c0=collections.Counter({k:0 for k in COUNTS}); c0.update(target_bases=n,masked_bases=int(mask.sum()),joint_indel_anchors=int(joint.sum()))
  for k in x.keys()|y.keys():
   u=x.get(k,{}); v=y.get(k,{})
   if joint[k]: c0.update(indel_a_alleles=len(u),indel_b_alleles=len(v),indel_allele_intersection=len(u.keys()&v.keys()),indel_allele_union=len(u.keys()|v.keys()),indel_dosage_agree=sum(u[z]==v[z] for z in u.keys()&v.keys()))
   else: c0.update(indel_a_outside_joint=len(u),indel_b_outside_joint=len(v))
  for d in (0,1):
   c=c0.copy(); av=(a[d]>0)&~mask; bv=(b[d]>0)&~mask; both=av&bv; g=a[d,both]; h=b[d,both]; r=ra[both]; assert np.array_equal(r,rb[both]); eq=g==h; nr=(g!=r*6)|(h!=r*6); het=(g//5!=g%5)|(h//5!=h%5)
   c.update(joint_callable=int(both.sum()),a_only_callable=int((av&~bv).sum()),b_only_callable=int((bv&~av).sum()),genotype_agree=int(eq.sum()),genotype_disagree=int((~eq).sum()),nonreference_joint_sites=int(nr.sum()),nonreference_genotype_agree=int((nr&eq).sum()),heterozygote_union=int(het.sum()),heterozygote_agree=int((het&eq).sum()))
   for z in range(1,5):
    u=((g//5==z)|(g%5==z))&(r!=z); v=((h//5==z)|(h%5==z))&(r!=z); c.update(snp_allele_intersection=int((u&v).sum()),snp_allele_union=int((u|v).sum()))
   c['neither_callable']=n-c['masked_bases']-c['joint_callable']-c['a_only_callable']-c['b_only_callable']; out[i,j,bool(d)]=c
 return out
