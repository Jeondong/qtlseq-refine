"""Retrospective windows wholly inside published intervals on a 0-bp anchored grid."""
from pathlib import Path
import pandas as pd, numpy as np
R=Path(__file__).resolve().parents[1]
rows=[]
for ds,file,ch,left,right,sign,source in [
 ('OsABCI8','Albino','chr11',8400000,18400000,-1,'Table 1'),
 ('qHT1','HT','chr01',1,7700000,-1,'Table 1'),
 ('qHT1','HT','chr01',1000000,7700000,-1,'Results'),
 ('OsLESV','LESV','chr11',19600000,26800000,1,'Results')]:
 a=pd.read_csv(next((R/'inputs').glob(file+'*tsv')),sep='\t',header=None)
 a=a[(a[0]==ch)&a[1].between(left,right)].sort_values(1)
 for filt in ['ALL','p99']:
  b=a if filt=='ALL' else a[a[9].abs()>=a[5]]
  for kb,step in [(2000,100),(1000,50),(500,10),(100,5),(10,5)]:
   w=kb*1000
   start=np.arange(0,right-w+1,step*1000);start=start[start>=left-1]
   l,r=np.searchsorted(b[1],[start,start+w]);cs=np.r_[0,np.rint(b[9].values*10000).astype(int).cumsum()]
   for m in [1,2,3,5,10]:
    valid=r-l>=m;row=[ds,source,left,right,filt,len(b),kb,step,m,valid.sum()]
    if valid.any():
     y=np.where(valid,sign*(cs[r]-cs[l])/np.maximum(r-l,1),-np.inf);i=y.argmax()
     row.extend([(start[i]+w/2)/1e6,r[i]-l[i],sum(y==y[i]),sign*y[i]/10000])
    rows.append(row)
d=pd.DataFrame(rows,columns='dataset source left_bp right_bp filter records kb step m windows peak_Mb n ties mean'.split())
d.to_csv(R/'data/S1d.tsv',index=False,sep='\t')
print(d.query('filter=="p99" and kb==10 and m in [1,2,10]').to_string(index=False))
