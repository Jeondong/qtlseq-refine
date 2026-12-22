from pathlib import Path
import sys, numpy as np,pandas as pd
from scipy.stats import binom
from multiprocessing import Pool
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'inputs'))
import benchmark as B
def cut(n,k,d,e):
 def prob(b):
  x=np.arange(2*b+1);return binom.pmf(np.arange(d+1)[:,None],d,e+(1-2*e)*x/(2*b))@binom.pmf(x,2*b,.5)
 v=abs(np.subtract.outer(np.arange(d+1),np.arange(d+1)))
 return np.searchsorted(np.bincount(v.ravel(),np.outer(prob(n),prob(k)).ravel()).cumsum(),.99)/d
def generate(c,s,rng,mode,n,k):
 # Draw genotypes at the causal marker, then propagate selected F1 gametes
 # independently left and right under a Poisson crossover process.
 i=rng.integers(300,2700);q=rng.integers(2,size=(400,2));g=q.sum(1)
 if mode in ('dom','rec'):
  z=g>0 if mode=='dom' else g==2
  lo=rng.choice(np.where(~z)[0],n,replace=False);hi=rng.choice(np.where(z)[0],k,replace=False)
 else:
  y=rng.normal(size=400)
  if mode=='add':y=g+y*np.sqrt(.5*.7/.3)
  ix=y.argsort();lo=ix[:n];hi=ix[-k:]
 b=q[np.r_[lo,hi]].ravel();ne=rng.poisson(1.2,len(b));events=rng.integers(0,3000,ne.sum())
 # uniform breakpoints binned at the next marker (half cells at ends)
 events=np.searchsorted(s['g'],rng.uniform(0,1.2,ne.sum()))
 h=np.zeros((len(b),3001),dtype=np.uint8);np.add.at(h,(np.repeat(np.arange(len(b)),ne),events),1)
 h=np.cumsum(h[:,:3000],axis=1,dtype=np.uint8)&1;h^=(h[:,i]^b).astype('uint8')[:,None]
 def reads(x):return rng.binomial(40,.005+.99*x.mean(axis=0))
 return reads(h[:2*n]),reads(h[2*n:]),s['pos'][i]
def run(job):
 name,n,k=job; replay=name in B.SCENARIOS
 c={**B.BASE,**B.SCENARIOS.get(name,{})};s=B.setup(c);p=cut(n,k,c['depth'],c['error'])
 if replay:assert p==s['cuts'][1]
 st,mid,l,r=s['grids'][100000];modes=['cal','null','add']+([] if replay else ['dom','rec'])
 streams=np.random.SeedSequence([20260914,list(B.SCENARIOS).index(name)] if replay else [20261214,n,k]).spawn(len(modes))
 out=[];cal={m:[] for m in [1,2,10]}
 for mode,stream in zip(modes,streams):
  rng=np.random.default_rng(stream)
  for j in range(2000 if mode=='cal' else 1000):
   a,b,t=B.simulate(c,s,rng,mode=='add') if replay else generate(c,s,rng,mode,n,k)
   delta=(b-a)/c['depth'];v,cnt=B.window_mean(delta,abs(delta)>p,l,r,1)
   for m in cal:
    entry=np.where(cnt>=m,abs(v),np.nan),st,st+100000,cnt
    if mode=='cal':cal[m].append(B.maxscore(entry));continue
    e=B.evaluate(entry,threshold[m],t)
    if mode=='null':e['covered']=False
    out.append(dict(design=name,n1=n,n2=k,model=mode,rep=j,m=m,p99=p,threshold=threshold[m],finite=np.isfinite(e['peak_error_mb']),det=e['detected'],cover=e['covered'],width=e['total_width_mb'],error=e['peak_error_mb'] if mode!='null' else np.nan))
  if mode=='cal':threshold={m:np.sort(x)[1900] for m,x in cal.items()}
  print(name,mode,flush=True)
 return pd.DataFrame(out)
if __name__=='__main__':
 jobs=[(name,20,20) for name in ['baseline','weak_QTL','low_depth']]+[(f'F2_{n}_{k}',n,k) for n,k in [(10,15),(8,12),(11,13),(10,10),(12,12)]]
 with Pool(8) as pool:d=pd.concat(pool.map(run,jobs))
 d.to_csv(R/'data/F2_replicates.tsv.gz',sep='\t',index=False)
 rows=[]
 for (design,m),g in d.groupby(['design','m']):
  h=g[g.model=='null']
  for model,a in g[g.model!='null'].groupby('model'):
   rows.append([design,m,model,h.p99.iloc[0],h.threshold.iloc[0],h.finite.sum(),h.det.sum(),a.cover.sum(),a.det.sum(),a.finite.sum(),a.width[a.det].median(),a.error.median()])
 pd.DataFrame(rows,columns='design m model site_p99 cutoff null_finite null_calls included detected finite width error'.split()).to_csv(R/'data/S10.tsv',sep='\t',index=False)
