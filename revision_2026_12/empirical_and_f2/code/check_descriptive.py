"""Check Supplementary Data S3–S6 from full-precision draws. Supply their folder as argv[1]."""
from gen import simulate
import sys
from pathlib import Path
import numpy as np
import pandas as pd
def read(i):
 return pd.read_csv(next(Path(sys.argv[1]).glob('Supplementary_Data_S'+str(i)+'_*tsv*')),sep='\t')
for i in [1,2]:
 a=read(2*i+1);b=read(2*i+2)
 print(i,b.shape,b.sim_i.nunique(),a.columns.tolist(),flush=True)
 ls=[]; rng=np.random.RandomState(42 if i==1 else 2025)
 for sid,g in b.groupby('sim_i'):
  x,v=simulate(rng);o=x.argsort();x=x[o];v=v[o];assert abs(x-g.pos_bp.values).max()<.0500001 and abs(v-g.delta.values).max()<.000000501,sid
  for w in ([2e6,5e5,1e5] if i==1 else [2e6,1e6,5e5,1e5,1e4]):
   step=w/10 if i==1 else max(1000,w/20)
   st=np.arange(0,30e6,step);mid=st+w/2
   for q in ([0,.95,.99] if i==1 else [.99]):
    keep=abs(v)>=np.quantile(abs(v),q)
    ix=x[keep];y=v[keep];lo,hi=np.searchsorted(ix,[st,st+w]);ok=hi-lo>=2
    val=np.array([y[a1:b1].mean() for a1,b1 in zip(lo[ok],hi[ok])]);cent=mid[ok]/1e6
    assert len(val)>0
    pos=cent[val.argmax()];err=pos-15
    if i==1:
     sig=val[abs(cent-15)<=2.5].mean();sd=val.std();span=np.ptp(cent[val>=.5*val.max()])
     ls.append([len(ix),sig,sd,sig/sd,span,abs(err),int(abs(err)<=2.5)])
    else:ls.append([w/1e6,w,err-w/2e6,err,abs(err-w/2e6),abs(err)])
 f=pd.DataFrame(ls,columns=a.columns[2:] if i==1 else a.columns)
 for col in f:
  diff=(a[col]-f[col]).abs();print(col,len(diff),diff.max(),flush=True);assert diff.max()<1e-10
