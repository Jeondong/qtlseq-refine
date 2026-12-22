from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import binom
from functools import lru_cache
R=Path(__file__).resolve().parents[1]
@lru_cache(None)
def prob(d,n,F):
 # F2 heterozygosity 1/2, halved at each selfing
 h=2.**(1-F);q=np.polynomial.polynomial.polypow([(1-h)/2,h,(1-h)/2],n)
 return binom.pmf(np.arange(d+1)[:,None],d,np.arange(2*n+1)/(2*n))@q
rows=[]
for stem,n,k in [('Albino',10,15),('HT',8,12),('LESV',11,13)]:
 a=pd.read_csv(next((R/'inputs').glob(stem+'*.tsv')),sep='\t',header=None);a['lo']=a[[3,4]].min(axis=1);a['hi']=a[[3,4]].max(axis=1)
 g=a.groupby(['lo','hi']).size().sort_values(ascending=False).head(60)
 for (lo,hi),count in g.items():
  b=a[(a.lo==lo)&(a.hi==hi)]
  x=np.arange(lo+1)[:,None]/lo;y=np.arange(hi+1)/hi
  s=abs(x-y).ravel();idx=s.argsort()
  for F,u,v in [(2,n,k),(2,k,n),(2,20,20),(9,n,k),(2,n,n),(2,k,k)]:
   p=np.outer(prob(lo,u,F),prob(hi,v,F))*((x>=.3)|(y>=.3))
   q=s[idx[np.searchsorted(p.ravel()[idx].cumsum()/p.sum(),[.95,.99])]]
   rows.append([stem,lo,hi,count,F,u,v,b[6].mean(),b[5].mean(),*q])
d=pd.DataFrame(rows,columns='input low high records F n1 n2 stored95 stored99 fit95 fit99'.split())
d.to_csv(R/'data/S2_depth.tsv',sep='\t',index=False)
for f in ['95','99']:d['RMSE'+f]=(d['stored'+f]-d['fit'+f])**2
t=d.groupby(['input','F','n1','n2'])[['RMSE95','RMSE99']].mean()**.5
print(t);t.to_csv(R/'data/S2.tsv',sep='\t')
sens=[];fit=[]
for ds,stem,ch,n,k,sg in [('OsABCI8','Albino','chr11',10,15,-1),('qHT1','HT','chr01',8,12,-1),('OsLESV','LESV','chr11',11,13,1)]:
 a=pd.read_csv(next((R/'inputs').glob(stem+'*.tsv')),sep='\t',header=None)
 low=a[[3,4]].min(axis=1);high=a[[3,4]].max(axis=1);pairs=pd.MultiIndex.from_arrays([low,high])
 designs=[(2,n,k),(2,k,n),(2,n,n),(2,k,k),(2,20,20),(9,n,k)]
 lookup={}
 for lo,hi in pairs.unique():
  x=np.arange(lo+1)[:,None]/lo;y=np.arange(hi+1)/hi
  s=abs(x-y).ravel();idx=s.argsort();valid=((x>=.3)|(y>=.3))
  for F,u,v in designs:
   p=np.outer(prob(lo,u,F),prob(hi,v,F))*valid
   lookup[lo,hi,F,u,v]=s[idx[np.searchsorted(p.ravel()[idx].cumsum()/p.sum(),.99)]]
 for F,u,v in designs:
  pred=pd.Series({(lo,hi):lookup[lo,hi,F,u,v] for lo,hi in pairs.unique()}).reindex(pairs).values
  fit.append([ds,F,u,v,len(a),np.sqrt(np.mean((pred-a[5])**2))])
  for scope in (['archived','chromosome'] if stem=='HT' else ['archived']):
   b=a[(a[0]==ch)&(abs(a[9])>=np.round(pred,4))].sort_values(1)
   if scope=='archived' and stem=='HT':b=b[b[1]<6000000]
   for w,step in [(2000,100),(100,5),(10,5)]:
    st=np.arange(0,b[1].max()+1,step*1000);l,r=np.searchsorted(b[1],[st,st+w*1000]);cs=np.r_[0,np.rint(b[9].values*10000).astype(int).cumsum()]
    for m in [1,2,10]:
     z=(r-l)>=m;out=[ds,scope,F,u,v,len(b),w,m,z.sum()]
     if z.any():
      i=np.argmax(np.where(z,sg*(cs[r]-cs[l])/np.maximum(r-l,1),-np.inf));out+=[(st[i]+w*500)/1e6,r[i]-l[i]]
     sens.append(out)
for name,tab,cols in [('S2_all',fit,'dataset F n1 n2 records RMSE99'),('S2_peaks',sens,'dataset scope F n1 n2 kept kb m windows peak_Mb n')]:
 pd.DataFrame(tab,columns=cols.split()).to_csv(R/'data'/(name+'.tsv'),sep='\t',index=False)
