"""Compare sorted all-site TSVs on a fixed reference interval. Diploid biallelic SNPs only."""
import argparse,json,itertools

def rows(path,chrom,start,end,dpmin=5,dpmax=40,gqmin=20):
    prev=0
    with open(path) as f:
        for line in f:
            c,p,ref,alt,gt,dp,gq=line.rstrip('\n').split('\t'); p=int(p)
            if c!=chrom or not start<=p<=end: raise ValueError('outside target')
            if p<=prev: raise ValueError('duplicate or unsorted position')
            prev=p
            alleles=gt.replace('|','/').split('/')
            call=None
            if (len(ref)==1 and ref in 'ACGT' and (alt=='.' or (len(alt)==1 and alt in 'ACGT' and alt!=ref)) and len(alleles)==2 and all(x in ('0','1') for x in alleles) and not (alt=='.' and '1' in alleles) and dp!='.' and gq!='.' and dpmin<=int(dp)<=dpmax and int(gq)>=gqmin):
                call=tuple(sorted(ref if x=='0' else alt for x in alleles))
            yield p,ref,call

def compare(a,b,chrom,start,end):
    aa=iter(rows(a,chrom,start,end)); bb=iter(rows(b,chrom,start,end)); x=next(aa,None); y=next(bb,None)
    r=dict(nonreference_joint_sites=0,nonreference_genotype_agree=0,heterozygote_union=0,heterozygote_agree=0,target_bases=end-start+1,a_callable=0,b_callable=0,joint_callable=0,genotype_agree=0,allele_intersection=0,allele_union=0,a_only_callable=0,b_only_callable=0,a_variant_outside_joint=0,b_variant_outside_joint=0)
    while x is not None or y is not None:
        p=min(z[0] for z in (x,y) if z is not None); u=x if x is not None and x[0]==p else None; v=y if y is not None and y[0]==p else None
        if u and v and u[1]!=v[1]: raise ValueError('reference mismatch')
        ca=u[2] if u else None; cb=v[2] if v else None
        r['a_callable']+=ca is not None; r['b_callable']+=cb is not None
        if ca is not None and cb is not None:
            r['joint_callable']+=1; r['genotype_agree']+=ca==cb
            sa=set(ca)-{u[1]}; sb=set(cb)-{v[1]}; r['allele_intersection']+=len(sa&sb); r['allele_union']+=len(sa|sb)
            if sa or sb:
                r['nonreference_joint_sites']+=1; r['nonreference_genotype_agree']+=ca==cb
            if len(set(ca))==2 or len(set(cb))==2:
                r['heterozygote_union']+=1; r['heterozygote_agree']+=ca==cb
        elif ca is not None:
            r['a_only_callable']+=1; r['a_variant_outside_joint']+=bool(set(ca)-{u[1]})
        elif cb is not None:
            r['b_only_callable']+=1; r['b_variant_outside_joint']+=bool(set(cb)-{v[1]})
        if u: x=next(aa,None)
        if v: y=next(bb,None)
    r['neither_callable']=r['target_bases']-r['joint_callable']-r['a_only_callable']-r['b_only_callable']
    r['genotype_agreement']=r['genotype_agree']/r['joint_callable'] if r['joint_callable'] else None
    r['allele_jaccard']=r['allele_intersection']/r['allele_union'] if r['allele_union'] else None
    for num,den,key in [("nonreference_genotype_agree","nonreference_joint_sites","nonreference_genotype_concordance"),("heterozygote_agree","heterozygote_union","heterozygote_concordance")]:
        r[key]=r[num]/r[den] if r[den] else None
    return r
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('a');p.add_argument('b');p.add_argument('chrom');p.add_argument('start',type=int);p.add_argument('end',type=int); a=p.parse_args(); assert 1<=a.start<=a.end; print(json.dumps(compare(a.a,a.b,a.chrom,a.start,a.end),indent=2))
