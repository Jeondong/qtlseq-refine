import pandas as pd,numpy as np
from pathlib import Path
R=Path(__file__).resolve().parents[1];I=R/'inputs';O=R/'data'
def load(f):return pd.read_csv(f,sep='\t',keep_default_na=False,na_values=[''])
d=load(I/'benchmark_replicates.tsv.gz')
t=load(I/'benchmark_thresholds.tsv').set_index(['scenario','method'])
new=load(O/'F2_replicates.tsv.gz')
assert len(d)==364000 and len(new)==78000
rows=[]
def ci(k):
 p=k/1000;z=1.96;a=1+z*z/1000;b=p+z*z/2000;c=z*np.sqrt(p*(1-p)/1000+z*z/4000000);return [(b-c)/a,(b+c)/a]
for (sc,met),g in d.groupby(['scenario','method']):
 a=g[g.stage=='qtl'].set_index('replicate');h=g[g.stage=='null'].set_index('replicate')
 assert len(a)==len(h)==1000
 cut=t.loc[(sc,met),'threshold']
 if np.isneginf(cut):assert (g.detected==g.peak_error_mb.notna()).all()
 if sc in ['baseline','weak_QTL','low_depth'] and met in ['p99_100kb','p99_n1_100kb']:
  sub=new[(new.design==sc)&(new.m==(10 if met=='p99_100kb' else 1))]
  for z,model in [(a,'add'),(h,'null')]:
   v=sub[sub.model==model].set_index('rep')
   assert np.all(z.detected.values==v.det.values) and np.allclose(z.total_width_mb,v.width)
   if model=='add':assert np.all(z.covered.values==v.cover.values) and np.allclose(z.peak_error_mb,v.error,equal_nan=True)
 rows.append([sc,met,cut,h.peak_error_mb.count(),h.detected.sum(),*ci(h.detected.sum()),a.covered.sum(),*ci(a.covered.sum()),a.detected.sum(),a.peak_error_mb.count(),a.total_width_mb[a.detected].median(),a.total_width_mb.median(),a.peak_error_mb.median()])
pd.DataFrame(rows,columns='scenario method threshold null_finite null_calls FPR_L FPR_U included incl_L incl_U detected finite width_detected width_all error_finite'.split()).to_csv(O/'S8.tsv',sep='\t',index=False)
rows=[]
for sc,g in d[d.stage=='qtl'].groupby('scenario'):
 for w in [100,500,2000]:
  for ref in ['ALL_'+str(w)+'kb','p99_n1_'+str(w)+'kb']+(['G_tricube_h1Mb','p99_fraction_2000kb'] if w==2000 else []):
   a,b=[g[g.method==k].set_index('replicate') for k in [ref,f'p99_{w}kb']]
   mask=a.detected&b.detected;err=(b.peak_error_mb-a.peak_error_mb).dropna()
   diff=b.covered.astype(int)-a.covered.astype(int)
   rows.append([sc,w,ref,diff.mean(),sum(diff==1),sum(diff==-1),mask.sum(),a.total_width_mb[mask].median(),b.total_width_mb[mask].median(),len(err),a.peak_error_mb.loc[err.index].median(),b.peak_error_mb.loc[err.index].median(),err.median()])
pd.DataFrame(rows,columns='scenario kb reference inclusion_change gains losses both_called width_ref width_p99 both_finite error_ref error_p99 median_paired_change'.split()).to_csv(O/'S9.tsv',sep='\t',index=False)
