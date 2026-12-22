from pathlib import Path
import sys,numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
import benchmark as B
root=Path(__file__).resolve().parents[1]
work=root/'work';work.mkdir(exist_ok=True)
names=['baseline','weak_QTL','low_depth']
def fields(a,b,d,pos,chrom='1'):
 # Synthetic biallelic data. GQ & QUAL are zero placeholders. The GQ cutoff is 0.
 x=pd.DataFrame(dict(CHROM=chrom,POS=np.asarray(pos,dtype=int),REF='A',ALT='C',QUAL=0))
 for label,z in [('B1',a),('B2',b)]:
  x[label+'.GT']=np.where(z==0,'A/A',np.where(z==d,'C/C','A/C'))
  x[label+'.AD']=[f'{d-i},{i}' for i in z];x[label+'.GQ']=0
 return x
def generate(name):
 c={**B.BASE,**B.SCENARIOS[name]};s=B.setup(c);d=c['depth'];pos=s['pos']
 streams=np.random.SeedSequence([20260914,list(B.SCENARIOS).index(name)]).spawn(3)
 pairs=np.empty((4000,2,len(pos)),np.uint8);truth=np.empty(4000)
 t=0
 for stage,stream in zip(['cal','null','qtl'],streams):
  rng=np.random.default_rng(stream)
  for i in range(2000 if stage=='cal' else 1000):
   a,b,v=B.simulate(c,s,rng,stage=='qtl');pairs[t]=[a,b];truth[t]=v if stage=='qtl' else np.nan
   if i==0 and stage=='qtl':
    out=work/name;out.mkdir(exist_ok=True)
    fields(a,b,d,pos).to_csv(out/'bulks.tsv',sep='\t',index=False)
   t+=1
 pairs.tofile(work/(name+'.bin'));np.save(work/(name+'.npy'),truth)
 print(name,t,'complete',flush=True)
if __name__=='__main__':
 with ProcessPoolExecutor(3) as pool:list(pool.map(generate,names))
