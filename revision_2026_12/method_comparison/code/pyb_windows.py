"""Derive raw sSV fractions using the published program's observed site output.
Use the same complete grid as the original benchmark. The package plots stop at the last SNP.
Each count pair is represented in the CLI input. Check all retained pairs and every native reference window.
"""
from prepare import *
from scipy.stats import fisher_exact
import shutil
tables=root/'tables';tables.mkdir(exist_ok=True)
def grid(d):
 g=work/('grid'+str(d));df=pd.read_csv(g/'Results/sv_fagz.csv')
 obj=pd.read_csv(g/'bulks.tsv',sep='\t');pv=np.full((d+1,d+1),np.nan)
 a=np.array([int(z.split(',')[1]) for z in obj['B1.AD']]);b=np.array([int(z.split(',')[1]) for z in obj['B2.AD']])
 assert len(set(zip(a,b)))==(d+1)**2
 pv[df['B1.AD_ALT'],df['B2.AD_ALT']]=df['FE_P']
 i,j=np.indices(pv.shape);ok=~(((3*i>2*d)&(3*j>2*d))|((3*i<d)&(3*j<d)))
 assert np.array_equal(ok,np.isfinite(pv))
 rows=[]
 for a,b in np.ndindex(pv.shape):
  fisher=fisher_exact([[a,d-a],[b,d-b]]).pvalue
  if ok[a,b]:assert (pv[a,b]<.01)==(fisher<.01),(a,b,pv[a,b],fisher)
  rows.append((d,a,b,ok[a,b],pv[a,b],fisher))
 return pv,rows
def compute(name,grid):
 d=15 if name=='low_depth' else 40
 pairs=np.fromfile(work/(name+'.bin'),dtype=np.uint8).reshape(4000,2,3000)
 starts=np.arange(281)*10
 def count(q):
  cs=np.pad(q.cumsum(1,dtype=np.int32),[(0,0),(1,0)])
  return cs[:,starts+200]-cs[:,starts]
 vals=grid[pairs[:,0],pairs[:,1]]
 total=count(np.isfinite(vals));signif=count(vals<.01)
 assert total.min()>=10
 raw=signif/total
 # Cross-check the first QTL chromosome of each design against the complete CLI job.
 out=work/name/'Results'
 df=pd.read_csv(out/'sliding_windows.csv')
 sv=pd.read_csv(out/'sv_fagz.csv')
 assert np.array_equal(sv.POS.to_numpy(),np.flatnonzero(np.isfinite(vals[3000]))*10000+5000)
 assert np.allclose(sv.FE_P,vals[3000][np.isfinite(vals[3000])],rtol=0,atol=1e-12)
 assert len(df)==280 and np.array_equal(df.POS,starts[:-1]*10000+1)
 assert np.array_equal(df.totalSV,total[3000,:-1]) and np.array_equal(df.sSV,signif[3000,:-1])
 assert np.allclose(df['sSV/totalSV'],raw[3000,:-1],rtol=0,atol=1e-14)
 np.save(work/(name+'.pyb.npy'),raw)
 for f in ('sliding_windows.csv','sv_fagz.csv','threshold.txt'):
  shutil.copyfile(out/f,tables/(name+'_PyBSASeq_'+f))
 print(name,total.min(),len(sv),len(df),'validated')
 return [name,len(sv),len(df),int(total.min()),int(total.max())]
if __name__=='__main__':
 g,checks,rows={},[],[]
 for d in [15,40]:
  g[d],t=grid(d);rows+=t
 pd.DataFrame(rows,columns=['depth','alt1','alt2','retained','FE_P','scipy_fisher']).to_csv(tables/'PyBSASeq_count_grid.tsv',index=False,sep='\t')
 for name in names: checks.append(compute(name,g[15 if name=='low_depth' else 40]))
 pd.DataFrame(checks,columns=['scenario','sites_checked_first','windows_checked_first','minimum_support_all','maximum_support_all']).to_csv(tables/'PyBSASeq_checks.tsv',sep='\t',index=False)
