"""Render Figures 1, 3, 4, 8, 9, S1 and S2 from tabulated results. No population simulation."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
R=Path(__file__).resolve().parents[1]
for sub in ['SVG','preview']:(R/sub).mkdir(exist_ok=True)
def export(fig,n):
 from matplotlib.text import Text
 factor=fig.get_figwidth()/7.0866
 fig.canvas.draw()
 for t in fig.findobj(Text):
  t.set_fontsize(max(t.get_fontsize(),8.12*factor))
 for ax in fig.axes:
  for obj in ax.lines:
   if obj.get_linestyle() not in ['None','none',''] and obj.get_linewidth()>=1.05: obj.set_linewidth(2.02*factor)
 fig.canvas.draw()
 fig.savefig(R/f'SVG/Figure_{n}.svg',metadata={'Date':None})
 fig.savefig(R/f'preview/Figure_{n}.png',dpi=180)
 plt.close(fig)
ink='#333333';blue='#3C5488';mid='#7DA8CB';light='#8DACC9';red='#C44E52';grey='#888888';pale='#D7D9DC'
plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'rice-v5','font.family':'Liberation Sans','font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'text.color':ink,'axes.edgecolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,'axes.titlesize':11,'xtick.labelsize':9.5,'ytick.labelsize':9.5,'legend.frameon':False,'xtick.major.size':3,'ytick.major.size':3,'lines.solid_capstyle':'butt'})
def tag(ax,letter,xx=-.12,yy=1.075):
 ax.text(xx,yy,letter,weight='bold',fontsize=14,transform=ax.transAxes,ha='left',va='center')
# Illustrative example. The full set is used for the window means.
rng=np.random.default_rng(537)
x=np.arange(0,30000000,1500)/1e6
y=np.clip(rng.normal(0,.12,len(x))+.66*np.exp(-((x-17)/1.8)**2)-.59*np.exp(-((x-7)/1.3)**2),-1,1)
p=.49+.035*np.cos(x*1.3);valid=abs(y)>=p
f=plt.figure(figsize=(10.6,3.85))
a=f.add_axes([.068,.195,.235,.694])
for i,u in enumerate([.011,.332,.705]):f.text(u,.917,'ABC'[i],weight='bold',size=14)
sel=np.arange(10,len(x),55)
for flag,col,sz in [(False,'#999999',7),(True,blue,12)]:
 m=sel[valid[sel]==flag];a.scatter(x[m],y[m],s=sz,color=col,lw=0,zorder=4)
for u in [1,-1]:a.plot(x,u*p,color=red,lw=1.15,ls='--')
a.axhline(0,lw=.6,c=pale);a.set(xlim=(0,30),ylim=(-1.06,1.06),xlabel='Position (Mb)',ylabel='ΔSNP-index',yticks=[-1,-.5,0,.5,1],xticks=[0,10,20,30])


for i,(kb,step) in enumerate([(2000,100),(1000,50),(500,10),(100,5),(10,5)]):
 b=f.add_axes([.456,.766-i*.142,.205,.128])
 left=np.arange(0,30-kb/1000,step/1000);lo,hi=np.searchsorted(x[valid],[left,left+kb/1000]);cs=np.r_[0,y[valid].cumsum()];v=(cs[hi]-cs[lo])/np.where(hi>lo,hi-lo,np.nan)
 b.axhline(0,c='#B7B7B7',lw=.7);b.plot(left+kb/2000,v,lw=.85,color=blue);b.set_xlim(0,30);b.set_ylim(-1,1)
 b.set_yticks([]);b.spines['left'].set_visible(False)
 if i!=4:b.spines['bottom'].set_visible(False);b.set_xticks([])
 else:b.set(xticks=[0,10,20,30],xlabel='Position (Mb)')
 b.text(-.13,.5,f'{kb:,} / {step}',va='center',ha='right',transform=b.transAxes,fontsize=10.5)
c=f.add_axes([.710,.19,.277,.695]);c.axis('off');c.set(xlim=(0,1),ylim=(0,1))
for xx,txt in [(.216,'Window'),(.55,'n'),(.73,'m = 2'),(.93,'m = 10')]:c.text(xx,.91,txt,ha='center',va='center',fontsize=10.3,weight='bold',fontstyle='normal' if txt=='Window' else 'italic')
for y0 in [.82,.045]:c.plot([.005,.995],[y0,y0],lw=.75,color=ink)
for i,(n,col) in enumerate([(1,grey),(4,mid),(12,blue)]):
 h=.68-i*.25;c.plot([.02,.45],[h,h],c=pale,lw=1.6);xx=np.linspace(.035,.435,n) if n>1 else [.235]
 c.scatter(xx,np.full(n,h),c=col,s=21,lw=0,zorder=3)
 for xx,txt in [(.55,str(n)),(.73,'Keep' if n>=2 else 'Omit'),(.93,'Keep' if n>=10 else 'Omit')]:c.text(xx,h,txt,va='center',ha='center',size=10.6)
export(f,1)
# Descriptive experiments, original seed-42 and seed-2025 tables
data=R/'inputs'/'descriptive'
# Direct per-window means. Check all first five draws against the archived table.
from gen import simulate
rng3=np.random.RandomState(42)
f,axs=plt.subplots(1,3,figsize=(10,3.72),sharey=True)
f.subplots_adjust(left=.095,right=.98,bottom=.19,top=.86,wspace=.13)
for j,ax in enumerate(axs):
 tag(ax,'ABC'[j],-.06,1.08)
 ax.axvspan(13.5,16.5,color='#eeeeee')
 ax.axvline(15,lw=1.05,ls='--',color='#636363')
 ax.set(xlim=(-.5,30.5),ylim=(-.45,1.075),xticks=[0,10,20,30],yticks=[-.4,0,.4,.8,1],xlabel='Position (Mb)')
axs[0].set_ylabel('Mean ΔSNP-index')
raw=pd.read_csv(data/'S3.tsv',sep='\t')
for sim in range(5):
 x,y=simulate(rng3);ix=x.argsort();x=x[ix];y=y[ix]
 for j,(q,col) in enumerate([(0,ink),(.95,blue),(.99,red)]):
  ok=abs(y)>=np.quantile(abs(y),q);v=y[ok];st=np.arange(0,30e6,1e4)
  l,r=np.searchsorted(x[ok],[st,st+1e5]);valid=(r-l)>=2
  vals=np.array([v[a:b].mean() for a,b in zip(l[valid],r[valid])]);cent=(st[valid]+5e4)/1e6
  assert np.isclose(vals.std(),raw.gw_noise.iloc[9*sim+6+j],atol=1e-12,rtol=0)
  print('Figure 3',sim,j,vals.min(),vals.max())
  vv=np.full(len(st),np.nan);vv[valid]=vals
  axs[j].plot((st+5e4)/1e6,vv,lw=.72,color=col,alpha=.68)
export(f,3)
a=pd.read_csv(data/'S3.tsv',sep='\t')
f,axs=plt.subplots(3,3,figsize=(9.4,7.8));f.subplots_adjust(left=.101,right=.985,top=.917,bottom=.065,wspace=.33,hspace=.41)
def box(ax,sets,xs,width,colors,show=False):
 bp=ax.boxplot(sets,positions=xs,widths=width,patch_artist=True,showfliers=show,whis=1.5,manage_ticks=False,
  boxprops=dict(lw=.8,color=ink),medianprops=dict(lw=1.1,color='#FFFFFF'),whiskerprops=dict(lw=.85,color=ink),capprops=dict(lw=.85,color=ink),flierprops=dict(marker='.',markersize=2,alpha=.5))
 for p,k in zip(bp['boxes'],colors):p.set_facecolor(k)
 for median in bp['medians']:
  if not show:median.set_color('#151515');median.set_linewidth(.8)
for j,w in enumerate(a.window.unique()):
 for i,(col,label) in enumerate([('qtl_signal','Mean ΔSNP-index'),('gw_noise','SD of window means'),('discriminability','Signal / SD')]):
  ax=axs[i,j];tag(ax,'ABCDEFGHI'[3*i+j],-.19,1.09)
  sets=[a.loc[(a.window==w)&(a.threshold==key),col].to_numpy() for key in ['All SNPs','p95','p99']]
  assert all(len(z)==600 and np.isfinite(z).all() for z in sets)
  box(ax,sets,[1,2,3],.54,[ink,blue,red])
  ax.set(xlim=(.45,3.55),xticks=[1,2,3],xticklabels=['All','p95','p99'])
  if not i:ax.set_ylim(.36,.998)
  else:ax.set_ylim(0,ax.get_ylim()[1]*1.04)
  if not j:ax.set_ylabel(label)
  ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
export(f,4)
# First archived replicate for 8A/B (reported precision); all 500 for C-F.
a=pd.read_csv(data/'S5.tsv',sep='\t')
z=pd.read_csv(data/'S6_first.tsv',sep='\t')
assert len(z)==12000 and (z.sim_i==0).all()
x=z.pos_bp.values;y=z.delta.values
m=abs(y)>=np.quantile(abs(y),.99);x=x[m];y=y[m];cs=np.r_[0,y.cumsum()]
f,axs=plt.subplots(3,2,figsize=(10.1,9.5));f.subplots_adjust(left=.098,right=.982,top=.961,bottom=.064,wspace=.30,hspace=.48)
for ax,l in zip(axs.flat,'ABCDEF'):tag(ax,l,-.20,1.075)
for ax,w in zip(axs[0],[2000000,100000]):
 st=np.arange(0,30e6-w+1,w/20);lo,hi=np.searchsorted(x,[st,st+w]);v=(cs[hi]-cs[lo])/np.where(hi-lo>=2,hi-lo,np.nan)
 peak=st[np.nanargmax(v)]/1e6;offset=w/2e6
 assert np.allclose(a[a.window_bp==w].iloc[0][['error_start','error_center']],[peak-15,peak+offset-15])
 ax.axvline(15,c=ink,lw=1.1,ls=(0,(5,3)))
 for off,col,ls in [(0,red,'-'),(offset,blue,'--')]:
  ax.axvline(peak+off,c=col,ls=':',lw=1.1)
  ax.plot(st/1e6+off,v,lw=1.2,c=col,ls=ls)
 ax.set(xlim=(10,20),ylim=(.90,.986),xlabel='Position (Mb)',ylabel='Mean ΔSNP-index',yticks=[.9,.92,.94,.96,.98])


ws=[.01,.1,.5,1.,2.];xi=np.arange(5);groups=[a[a.window_mb==w] for w in ws]
assert all(len(g)==500 for g in groups)
for ax in axs[1:].flat:ax.set(xticks=xi,xticklabels=['0.01','0.1','0.5','1','2'],xlim=(-.54,4.54),xlabel='Window size (Mb)')
ax=axs[1,0];ax.axhline(0,color=grey,lw=.7,ls='--')
for off,col,fill,name,ls,mk in [(-.17,red,red,'start','-','o'),(.17,blue,blue,'center','--','s')]:
 box(ax,[g['error_'+name].values for g in groups],xi+off,.30,[fill]*5,True)
 axs[1,1].plot(xi,[g['abs_err_'+name].median() for g in groups],marker=mk,c=col,ls=ls,ms=5,lw=1.4)
ax.set_ylabel('Signed peak error (Mb)');ax.set_ylim(-3.75,2.95)
axs[1,1].set_ylabel('Median absolute error (Mb)')
start=np.array([g.error_start.median() for g in groups]);center=np.array([g.error_center.median() for g in groups]);diff=np.abs(start)-np.abs(center)
ax=axs[2,0];ax.bar(xi,start,color=red,width=.56);ax.axhline(0,c=ink,lw=.8);ax.set(ylim=(-2.2,.12),ylabel='Median start error (Mb)')
ax=axs[2,1];ax.plot(xi,diff,color=ink,lw=1.35,marker='D',ms=4.7);ax.set(ylim=(-.095,1.245),ylabel='Reduction in |median error| (Mb)')
export(f,8)

# Matched 100 kb sensitivity comparison
plt.rcParams.update({'svg.fonttype':'none','font.family':'Liberation Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.titlesize':10.5,'axes.linewidth':.65,'text.color':'#333333','xtick.color':'#272727','ytick.color':'#333333'})
s=pd.read_csv(R/'data/S8.tsv',sep='\t');d=pd.read_csv(R/'data/S10.tsv',sep='\t')
f,axs=plt.subplots(1,3,figsize=(10,5.05));f.subplots_adjust(left=.246,right=.99,top=.895,bottom=.162,wspace=.22)
for t,(key,title0) in enumerate([('baseline','Baseline'),('weak_QTL','Weak effect'),('low_depth','Low depth')]):
 a=s[(s.method=='ALL_100kb')&(s.scenario==key)].iloc[0];rows=[(a.included/10,a.width_detected,a.null_calls/10)]+[(z.included/10,z.width,z.null_calls/10) for z in d[d.design==key].sort_values('m').itertuples()]
 for j,(ax,name,mx) in enumerate(zip(axs,['Inclusion (%)','Median called width (Mb)','Null detection (%)'],[100,18,8])):
  if not t:
   ax.set(xlim=(-mx*.02,mx*1.34),ylim=(.2,14.65));ax.set_xlabel(name,labelpad=6,fontsize=10.5);ax.text(-.065,1.054,'ABC'[j],transform=ax.transAxes,weight='bold',size=13);ax.set_yticks([]);ax.tick_params(axis='x',length=3,width=.6,labelsize=9);ax.set_xticks([[0,25,50,75,100],[0,5,10,15],[0,2.5,5,7.5]][j]);ax.grid(axis='x',color='#E7E7E7',lw=.6);ax.set_axisbelow(True)
   if j==2:ax.axvline(5,c=ink,ls=(0,(4,3)),lw=1.05)
  if j==0:ax.text(-1.01,12.5-5*t,title0,transform=ax.get_yaxis_transform(),va='center',weight='bold',size=10.4)
  for k,(row,l,col) in enumerate(zip(rows,['All ≥10','p99 ≥1','p99 ≥2','p99 ≥10'],[ink,grey,blue,red])):
   h=14-t*5-k;v=row[j];ax.plot([0,v],[h,h],lw=1.35,c=col,alpha=.83);ax.scatter(v,h,color=col,marker=['s','o','^','D'][k],s=30,edgecolor=col,linewidth=.4,zorder=3,clip_on=False)
   if j==0:ax.text(-.055,h,l,transform=ax.get_yaxis_transform(),ha='right',va='center',size=9.5)
   ax.text(max(v+mx*.039,5.45) if j==2 and 3.25<v<5.3 else v+mx*.039,h,f'{v:.3f}'.rstrip('0').rstrip('.') if j==1 else f'{v:.1f}',va='center',size=9.2)
  if t<2:ax.axhline(10-5*t,c='#BFBFBF',lw=.55)
export(f,9)
# Supplementary figures. Method labels refer to original scores, not rounded scores.
plt.rcParams.update({'axes.spines.left':True,'font.size':10.5})
s=s.set_index(['scenario','method'])
f,axs=plt.subplots(1,3,figsize=(10,4));f.subplots_adjust(left=.085,right=.99,top=.878,bottom=.155,wspace=.27)
for j,(key,ttl) in enumerate([('baseline','Baseline'),('weak_QTL','Weak effect'),('low_depth','Low depth')]):
 ax=axs[j];tag(ax,'ABC'[j],-.10,1.08)
 rows=[s.loc[(key,k)] for k in ['ALL_100kb','p99_100kb','p99_n1_100kb']]
 for ix,(col,name,c) in enumerate([('detected','QTL detected',blue),('included','True position included',red),('finite','No finite peak',grey)]):
  vals=np.array([q[col] for q in rows])/1000
  if ix==2:vals=1-vals
  ax.bar(np.arange(3)+(ix-1)*.25,vals,.23,color=c,label=name)
 ax.set(xticks=np.arange(3),xticklabels=['All\nmin 10','p99\nmin 10','p99\nmin 1'],ylim=(0,1.05))
 if not j:ax.set_ylabel('Fraction of QTL tests')

export(f,'S1')
keys=['baseline','weak_QTL','strong_QTL','small_bulk','large_bulk','low_depth','high_depth','low_recombination','high_recombination','heterogeneous_map','sparse_markers','dense_markers','differential_error']
lbl=['Baseline','Weak effect','Strong effect','Bulk 10','Bulk 50','Depth 15','Depth 80','0.5 cM/Mb','8 cM/Mb','Heterogeneous map','10 SNPs/Mb','400 SNPs/Mb','Read contamination']
f,axs=plt.subplots(1,4,figsize=(11,6.4));f.subplots_adjust(left=.199,right=.985,top=.920,bottom=.109,wspace=.19)
for j,(col,ttl) in enumerate([('included','Inclusion'),('error_finite','Peak error (Mb)'),('width_detected','Called width (Mb)'),('null_calls','Null detection')]):
 ax=axs[j];tag(ax,'ABCD'[j],-.052,1.054);ax.set_xlabel(ttl,labelpad=6)
 ax.set(yticks=np.arange(13),yticklabels=lbl if j==0 else [],ylim=(12.6,-.6))
 ax.grid(axis='x',color='#E9E9E9',lw=.65);ax.tick_params(axis='y',length=0,labelsize=10.2)
 for yv in np.arange(.5,12.5,1):ax.axhline(yv,c='#E3E3E3',lw=.45)
 if j==3:ax.axvline(.05,ls='--',c=ink,lw=.95)
 for m,(method,n,c,mk) in enumerate([('ALL_100kb','All',ink,'s'),('p95_100kb','p95',blue,'^'),('p99_100kb','p99',red,'o')]):
  frame=pd.DataFrame([s.loc[(k,method)] for k in keys]);xx=frame[col].to_numpy();yy=np.arange(13)+(m-1)*.224
  if j in [0,3]:
   xx=xx/1000;prefix='incl' if not j else 'FPR'
   ax.hlines(yy,frame[prefix+'_L'],frame[prefix+'_U'],colors=c,lw=1.)
  ax.scatter(xx,yy,s=17,c=c,marker=mk,label=n,zorder=3,lw=0)
 if j==0:ax.set(xticks=[0,.5,1],xlim=(-.05,1.05))
 elif j==3:ax.set(xticks=[0,.05,.1],xlim=(-.005,.105))
 elif j==1:ax.set(xticks=[0,1,2],xlim=(-.06,2.06))
 else:ax.set(xticks=[0,10,20,30],xlim=(-1,31))

export(f,'S2')
