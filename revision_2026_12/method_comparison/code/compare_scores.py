from prepare import *
import gzip
tables=root/'tables'
def read(p):return pd.read_csv(p,sep='\t',keep_default_na=False,na_values=[''])
def scores(name):
 c={**B.BASE,**B.SCENARIOS[name]};s=B.setup(c);d=c['depth']
 pairs=np.fromfile(work/(name+'.bin'),dtype=np.uint8).reshape(4000,2,3000)
 st,mid,l,r=s['grids'][2000000]
 result={}
 for method in ('ALL_2000kb','p99_2000kb'):
  a=np.empty((4000,281))
  for n,(a1,a2) in enumerate(pairs):
   diff=(a2.astype(int)-a1)/d
   mask=np.ones(len(diff),bool) if method=='ALL_2000kb' else abs(diff)>s['cuts'][1]
   a[n]=np.abs(B.window_mean(diff,mask,l,r,10)[0])
  result[method]=a
 result['PyBSASeq_ratio']=np.load(work/(name+'.pyb.npy'))
 paths=[work/f'{name}.{b}.gprime' for b in range(8)]
 if all(p.exists() for p in paths):
  gp=np.concatenate([np.fromfile(p,dtype='<f8') for p in paths]).reshape(4000,281)
  check=np.fromfile(work/(name+'.check'),dtype='<f8').reshape(4000,281)
  assert np.array_equal(gp,check) and np.isfinite(gp).all()
  result['QTLseqr_Gprime']=gp
 else:
  if '--preview' not in sys.argv:raise FileNotFoundError(paths)
  if (work/(name+'.check')).exists():result['QTLseqr_Gprime']=np.fromfile(work/(name+'.check'),dtype='<f8').reshape(4000,281)
 return result
def run():
 rows=[];summary=[];paired=[];maxima=[];ties=[]
 grid=np.arange(281)*100000;end=grid+2000000
 for name in names:
  truth=np.load(work/(name+'.npy'))
  for method,X in scores(name).items():
   mx=np.max(np.where(np.isfinite(X),X,-np.inf),axis=1)
   cutoff=np.sort(mx[:2000])[1900]
   maxima.extend([[name,method,i,v] for i,v in enumerate(mx[:2000])])
   q=X[3000:];mxq=mx[3000:];valid=np.isfinite(mxq)
   eq=np.isclose(q,mxq[:,None],rtol=0,atol=1.e-10)
   pos=grid/1e6+1.;tru=truth[3000:]/1e6
   med=[np.median(pos[v]) for v in eq[valid]]
   ties.append([name,method,valid.sum(),(eq.sum(1)>1).sum(),(mxq==1).sum() if method=='PyBSASeq_ratio' else None,np.median(abs(med-tru[valid]))])
   for i in range(2000,4000):
    alt=i>=3000
    out=B.evaluate((X[i],grid,end,np.zeros(len(grid))),cutoff,truth[i])
    rows.append([name,method,'qtl' if alt else 'null',i%1000,truth[i],mx[i],cutoff,out['detected'],out['covered'] if alt else None,out['total_width_mb'],out['peak_error_mb'] if alt else np.nan])
   print('scored',name,method,flush=True)
 data=pd.DataFrame(rows,columns='scenario method stage replicate truth_bp maximum cutoff detected included width_Mb error_Mb'.split())
 for (sc,met),g in data.groupby(['scenario','method'],sort=False):
  u=g[g.stage=='null'];q=g[g.stage=='qtl'].set_index('replicate');s=q[q.detected];assert len(u)==len(q)==1000
  b=data[(data.scenario==sc)&(data.stage=='qtl')&(data.method=='p99_2000kb')].set_index('replicate')
  assert np.array_equal(b.truth_bp,q.truth_bp)
  summary.append([sc,met,u.cutoff.iloc[0],u.detected.sum(),q.included.sum(),len(s),q.error_Mb.count(),s.width_Mb.median(),q.error_Mb.median(),*B.wilson(u.detected.sum(),1000),*B.wilson(q.included.sum(),1000)])
  if met!='p99_2000kb':
   a=q.included.astype(int);f=b.included.astype(int);common=b.detected&q.detected;chg=(b.error_Mb-q.error_Mb).dropna()
   paired.append([sc,met,(f-a).sum(),(f>a).sum(),(f<a).sum(),common.sum(),q.width_Mb[common].median(),b.width_Mb[common].median(),len(chg),chg.median()])
 sums=pd.DataFrame(summary,columns='scenario method cutoff null_calls included detected finite width_Mb error_Mb null_L null_U incl_L incl_U'.split())
 pairs=pd.DataFrame(paired,columns='scenario reference net_included gains losses both_detected width_ref_Mb width_p99_Mb both_finite median_error_change_Mb'.split())
 print(sums.iloc[:,:9].to_string(index=False));print(pairs.to_string(index=False))
 tie=pd.DataFrame(ties,columns="scenario method finite ties ratio_at_one error_median_of_tied_midpoints_Mb".split())
 print(tie.to_string(index=False))
 if '--preview' in sys.argv:return
 tie.to_csv(tables/'S11_ties.tsv',sep='\t',index=False)
 assert len(sums)==12 and len(data)==24000
 sums.to_csv(tables/'S11.tsv',sep='\t',index=False);pairs.to_csv(tables/'S11_paired.tsv',sep='\t',index=False)
 data.to_csv(tables/'evaluation.tsv.gz',sep='\t',index=False)
 pd.DataFrame(maxima,columns=['scenario','method','replicate','maximum']).to_csv(tables/'calibration.tsv.gz',sep='\t',index=False)
if __name__=='__main__':run()
