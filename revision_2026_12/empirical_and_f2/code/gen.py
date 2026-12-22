import numpy as np
def simulate(rng):
 x=rng.uniform(13.5e6,16.5e6,1200)
 y=rng.normal(.72,.12,1200)
 a=rng.uniform(0,13.5e6,5400)
 b=rng.uniform(16.5e6,30e6,5400)
 v=rng.normal(0,.2,10800)
 return np.r_[a,x,b],np.clip(np.r_[v[:5400],y,v[5400:]],-1,1)
