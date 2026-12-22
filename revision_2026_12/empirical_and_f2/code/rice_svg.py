from pathlib import Path
import pandas as pd,numpy as np,matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R=Path(__file__).resolve().parents[1];I=R/'inputs';O=R/'data';F=R/'SVG'
(R/'SVG').mkdir(exist_ok=True)
(R/'preview').mkdir(exist_ok=True)
def save(fig,n):
 from matplotlib.text import Text
 factor=fig.get_figwidth()/7.0866
 fig.canvas.draw()
 for t in fig.findobj(Text):
  t.set_fontsize(max(t.get_fontsize(),8.12*factor))
 for ax in fig.axes:
  for obj in ax.lines:
   if obj.get_linestyle() not in ['None','none',''] and obj.get_linewidth()>=1.05: obj.set_linewidth(2.02*factor)
 fig.canvas.draw()
 fig.savefig(F/f'Figure_{n}.svg',metadata={'Date':None});fig.savefig(R/'preview'/f'Figure_{n}.png',dpi=180);plt.close(fig)
plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'rice-v5','font.family':'Liberation Sans','font.size':10,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42})
orig_rc=plt.rcParams.copy()
fig,axes=plt.subplots(3,3,figsize=(10,7.1),sharex='col',sharey='row');fig.subplots_adjust(left=.09,right=.985,bottom=.17,top=.925,hspace=.15,wspace=.12)
scales=[(2000,100),(1000,50),(500,10),(100,5),(10,5)]
saved=pd.read_csv(I/'empirical_supported_windows.tsv',sep='\t',float_precision='round_trip')
audit=[];rows=[];means=[]
for j,(ds,stem,xl,ch,L,H,sign) in enumerate([('OsABCI8','Albino','abci8','chr11',17329608,17332992,-1),('qHT1','HT','qHT1','chr01',4665786,4667096,-1),('OsLESV','LESV','lesv','chr11',22175496,22178936,1)]):
 a=pd.read_csv(next(I.glob(stem+'*tsv')),sep='\t',names='chr pos type d1 d2 p99 p95 i1 i2 delta'.split())
 assert (a.p99>=a.p95).all() and max(abs(a.i2-a.i1-a.delta))<.00010001
 c=a[a.chr==ch].sort_values('pos');b=c[c.pos<6000000] if j==1 else c
 z=b[b.delta.abs()>=b.p99];x=pd.read_excel(next(I.glob(xl+'*xlsx'))).iloc[:,:2].dropna().to_numpy()
 assert sorted(map(tuple,x.round(4)))==sorted(map(tuple,z[['pos','delta']].values))
 audit.append([ds,len(a),sum(a.type=='indel'),a.duplicated(['chr','pos']).sum(),a[['d1','d2']].min().min(),a[['d1','d2']].max().max(),len(c),len(b),len(z),sum(z.type=='indel'),sum(z.p99==abs(z.delta)),z.pos.duplicated().sum(),c.p95.mean(),c.p99.mean(),max(abs(a.i2-a.i1-a.delta))])
 def avg(a,l,r,col):
  s=np.r_[0,np.cumsum(np.rint(a[col].values*10000).astype('int64'))]
  return (s[r]-s[l])/np.where(r>l,r-l,np.nan)/10000
 st=np.arange(0,c.pos.max()-2000000+1,100000);l,r=np.searchsorted(c.pos,[st,st+2000000]);mid=(st+1e6)/1e6
 ar={k:avg(c,l,r,k) for k in ['i1','i2','delta','p95','p99']};means.append(pd.DataFrame(dict(dataset=ds,mid_Mb=mid,n=r-l,**ar)))
 for t,(k,col) in enumerate(zip(['i1','i2','delta'],['#188757','#d67800','#3C5488'])):
  ax=axes[t,j];ax.scatter(c.pos/1e6,c[k],s=1.6 if j==2 else .7,color=col,alpha=.73 if j==2 else .38,lw=0,rasterized=False)
  ax.axhline(.5 if t<2 else 0,ls='--',color='#778899',lw=.8);ax.plot(mid,ar[k],color='#C44E52',lw=1.55)
  if t==0:ax.text(-.115,1.045,'ABC'[j],transform=ax.transAxes,fontsize=14,weight='bold')
  if j==0:ax.set_ylabel(['Bulk 1 index','Bulk 2 index','ΔSNP-index'][t])
  if t==2:
   for q,color in [('p95','#00873e'),('p99','#e58400')]:
    for u in [-1,1]:ax.plot(mid,u*ar[q],color=color,lw=1.4,ls='--' if q=='p95' else '-')
   ax.set_xlabel('Position (Mb)');ax.set_ylim(-1.07,1.07)
  else:ax.set_ylim(-.04,1.04)
 plt.rcParams.update({'font.family':'Liberation Sans','font.size':10.5,'axes.linewidth':.7,'xtick.labelsize':10,'ytick.labelsize':9.5,'text.color':'#202020','axes.labelcolor':'#202020'})
 figx,axs=plt.subplots(5,1,figsize=(9.0,7.95),sharex=True,sharey=True);figx.subplots_adjust(left=.104,right=.984,bottom=.127,top=.968,hspace=.266)

 for u,(w,step) in enumerate(scales):
  g=saved[saved.dataset==ds];g=g[(g.end-g.start)==w*1000].sort_values('start')
  ll,rr=np.searchsorted(z.pos,[g.start,g.end]);assert np.array_equal(rr-ll,g['count']) and np.allclose(avg(z,ll,rr,'delta'),g.value_mean,atol=1e-10,rtol=0)
  ax=axs[u];ax.axvline((L+H)/2e6,c='#C44E52',lw=1.1,ls='--');ax.set_ylim(-1.08,1.08);ax.set_yticks([-1,0,1]);ax.axhline(0,c='#d6dee7',lw=.7)
  for mask,col,marker,sz in [(g['count']==1,'#888888','o',8),(g['count'].between(2,9),'#7DA8CB','^',10),(g['count']>=10,'#3C5488','s',6)]:
   ax.scatter(g.mid[mask]/1e6,g.value_mean[mask],color=col,marker=marker,s=sz,lw=0,rasterized=False)
  ax.text(-.105,1.0,'ABCDE'[u],transform=ax.transAxes,fontsize=14,weight='bold',ha='left',va='center')
  for scope,h in [('archived',b),('chromosome',c)]:
   for kind in ['mixed','snp']:
    for fl in ['ALL','p95','p99']:
     v=h if kind=='mixed' else h[h.type=='snp']
     if fl!='ALL':v=v[v.delta.abs()>=v[fl]]
     st=np.arange(0,h.pos.max()+1,step*1000);l,r=np.searchsorted(v.pos,[st,st+w*1000]);cnt=r-l;vals=avg(v,l,r,'delta');mids=st+w*500
     if scope=='archived' and kind=='mixed' and fl=='p99':cnt=g['count'].values;vals=g.value_mean.values;mids=g.mid.values
     for m in [1,2,3,5,10]:
      sel=cnt>=m;out=[ds,scope,kind,fl,w,step,m,sum(sel)]
      if sel.any():
       best=np.max(sign*vals[sel]);ties=np.flatnonzero(sel&(sign*vals==best));ix=ties[0];p=mids[ix];out.extend([p/1e6,cnt[ix],vals[ix],len(ties),max(0,L-p,p-H)/1e6])
      rows.append(out)
 axs[-1].set_xlabel('Window midpoint (Mb)');axs[2].set_ylabel('Mean ΔSNP-index')
 figx.legend([Line2D([],[],marker=m,ls='',c=k) for m,k in zip(['o','^','s'],['#888888','#7DA8CB','#3C5488'])]+[Line2D([],[],ls='--',c='#C44E52')],['1 record','2–9 records','≥10 records','Candidate interval center' if j==1 else 'Reference interval center'],loc='lower center',ncol=4,frameon=False,columnspacing=1.25,handletextpad=.5)
 save(figx,j+5)
 plt.rcParams.update(orig_rc)
fig.legend([Line2D([],[],color=c,ls='--' if c=='#00873e' else '-') for c in ['#C44E52','#00873e','#e58400']],['2 Mb mean','± mean p95 (95%)','± mean p99 (99%)'],loc='lower center',ncol=3,frameon=False)
save(fig,2)
for name,table in [('S1a',pd.DataFrame(audit,columns='dataset total indel dual minDP maxDP chromosome archived_before archived_p99 retained_indels equality retained_dual mean95 mean99 delta_error'.split())),('S1c',pd.DataFrame(rows,columns='dataset scope type filter kb step_kb m supported peak_Mb n mean ties distance_Mb'.split())),('Figure2',pd.concat(means))]:
 table.to_csv(O/(name+'.tsv'),index=False,sep='\t')
