import csv,sys,math
from pathlib import Path
COUNTS=set(__import__('comparator').COUNTS)
def load(p):
 with p.open() as f:
  reader=csv.DictReader(f); fields=reader.fieldnames; rows={}
  for r in reader:
   k=(r.get('window',''),r['comparison'],r['endpoint'])
   if k in rows: raise ValueError(f'Duplicate key {k} in {p}')
   rows[k]=r
 return fields,rows
def verify(expected,actual):
 for name,n in [('Phase72_Window_Results.csv',60),('Phase72_Aggregated_Results.csv',6)]:
  af,a=load(expected/name); bf,b=load(actual/name)
  assert af==bf and a.keys()==b.keys() and len(a)==n,name
  for k,r in a.items():
   for col,v in r.items():
    w=b[k][col]
    if col in COUNTS: equal=int(v)==int(w)
    else:
     try: equal=math.isclose(float(v),float(w),rel_tol=1e-12,abs_tol=1e-12)
     except ValueError: equal=v==w
    assert equal,(name,k,col,v,w)
  print(name,'PASS',len(a),'rows')
if __name__=='__main__': verify(Path(__file__).parent,Path(sys.argv[1]))
