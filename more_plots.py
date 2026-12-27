from pathlib import Path
import math, csv, statistics as st, collections, hashlib,zipfile,shutil
from fractions import Fraction as F
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import NullLocator,FuncFormatter
import numpy as np
from PIL import Image
W=Path(__file__).resolve().parent;Y=W/'work';Q=W
O=W/'plots';O.mkdir(exist_ok=True)
def data(f):
 p=(Y/f) if f!='seed_checks.csv' else Q/f

 return list(csv.DictReader(p.read_text('utf-8-sig').splitlines()))
blue,red,teal,purple,ink='#174E79','#BC4A18','#007B77','#765596','#172B3E'
cs=[blue,red,teal,purple]
mpl.rcParams.update({'font.family':'Arial','font.size':8.4,'axes.labelsize':8.5,'axes.titlesize':9.1,'axes.titleweight':'bold','axes.titlepad':7,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#405162','xtick.color':ink,'ytick.color':ink,'xtick.labelsize':7.9,'ytick.labelsize':7.9,'xtick.major.size':2.5,'ytick.major.size':2.5,'mathtext.fontset':'stix','legend.fontsize':7.6,'legend.frameon':False,'legend.handlelength':2.1,'legend.borderaxespad':.3,'legend.labelspacing':.32,'lines.linewidth':1.28,'axes.axisbelow':True})
def save(f,k):
 f.savefig(O/f'Fig{k}.png',dpi=520,facecolor='white')
 im=Image.open(O/f'Fig{k}.png');im.thumbnail((1020,960));im.save(W/f'check{k}.png')
 plt.close(f)
def title(a,t,grid=True):
 a.set_title(t,loc='left')
 if grid:a.grid(axis='y',color='#D4DEE6',lw=.52)
def heat(a,z,xt,yt,c,top):
 a.imshow(z,aspect='auto',cmap=LinearSegmentedColormap.from_list('c',['#F2F6F9',c]),vmin=0,vmax=top)
 a.set_xticks(range(len(xt)),xt);a.set_yticks(range(len(yt)),yt);a.tick_params(length=0)
 for sp in a.spines.values():sp.set_visible(False)
 for i,row in enumerate(z):
  for j,t in enumerate(row):a.text(j,i,str(t),color='white' if t>=.62*top else ink,ha='center',va='center',weight='bold' if t else 'normal',size=8.6)
 a.set_xticks(np.arange(.5,len(xt)-1),minor=True);a.set_yticks(np.arange(.5,len(yt)-1),minor=True);a.tick_params(which='minor',length=0)
 a.grid(which='minor',color='white',lw=1.3,zorder=3)
# Certificate
nine=data('boxes/nine.csv')
def col(k):return [F(x[k])for x in nine]
u,v,l,h,t=map(col,['report_from','report_to','relaxed_low','relaxed_high','incompatible_report'])
assert len(u)==9 and u[1:]==v[:-1] and all(a<=b<=c for a,b,c in zip(u,t,v))
width=np.array([float(b-a)for a,b in zip(u,v)])
sep=np.array([float(a-b)*1e6 for a,b in zip(l[1:],h)])
assert np.all(sep>2.24) and sep.argmin()==7 and width.argmin()==2
print('widths',width,'separations',sep,'grid',.153/1024,'fraction',sum(width[2:5])/.153)
f,(a,b)=plt.subplots(1,2,figsize=(6.18,2.28));f.subplots_adjust(.096,.206,.986,.839,.332)
title(a,'(a)  Width of each report interval');title(b,'(b)  Separation of witness intervals')
a.set_yscale('log');a.set_ylim(7e-5,.13)
a.bar(range(1,10),width,bottom=0,color=[red if j==2 else blue for j in range(9)],width=.68)
a.axhline(.153/1024,ls='--',color=ink,lw=.9);a.text(8.94,.000204,'1,025-knot spacing',ha='right',fontsize=7.25,bbox=dict(facecolor='white',alpha=.97,pad=.7,edgecolor='none'))
a.set(xticks=range(1,10),ylabel='Report width',xlabel='Action index');a.set_yticks([1e-4,1e-3,1e-2,1e-1]);a.yaxis.set_minor_locator(NullLocator())
b.vlines(range(1,9),0,sep,lw=1.6,color=teal)
b.scatter(range(1,9),sep,s=22,color=[teal]*7+[red],zorder=4)
b.set(xticks=range(1,9),ylim=(0,5.7),ylabel=r'Shift gap ($\times 10^{-6}$)',xlabel=r'Left witness index $i$ in pair $(i,i+1)$')
b.text(8.34,2.71,'2.244',ha='right',color=red,fontsize=8)
save(f,2)
# Sampling and first-pass cost
bench=[r for r in data('measured/bench.csv') if r['repeat']=='0']
cost=collections.defaultdict(list);count={}
for r in bench:
 k=int(r['count']);cost[k].append(int(r['total_ns'])/1e6);count[r['seed'],r['radius']]=k
assert len(bench)==len(count)==1148 and sum(len(cost[k]) for k in [2,3])==987
ss=data('measured/sample.csv');knots=[17,65,257,1025];err=['0.006','0.0165','0.01651','0.016524','0.0165247058']
T={(r['radius'],int(r['knots'])):count[r['seed'],r['radius']]-int(r['lower']) for r in ss if r['seed']=='820085'}
z=[[T[x,k] for k in knots]for x in err];assert z==[[0]*4,[5,3,2,1],[6,4,3,1],[9,7,5,4],[18,16,14,13]]
assert len(ss)==60 and all(int(r['lower'])==count[r['seed'],r['radius']]for r in ss if r['seed']!='820085')
print('cost',[(k,len(v),st.median(v))for k,v in sorted(cost.items())])
f,(a,b)=plt.subplots(1,2,figsize=(6.18,2.43));f.subplots_adjust(.146,.198,.98,.85,.385)
title(a,'(a)  Shortfall by error radius',False)
heat(a,z,['17','65','257','1,025'],err,blue,18);a.set_xlabel('Report knots')
title(b,'(b)  Full solves across all boxes');b.set(xlabel='Minimum list length',ylabel='Elapsed time (ms)',xlim=(.8,23.2),ylim=(0,89),xticks=[2,5,9,13,18,22])
for k,vs in sorted(cost.items()):
 if len(vs)>1:
  b.vlines(k,min(vs),max(vs),lw=1.3,color='#8BB6CD')
  b.scatter(k,st.median(vs),s=19,color=blue,zorder=3,label='Median and range' if k==2 else None)
 else:b.scatter(k,vs[0],s=21,marker='D',facecolor='none',edgecolor=red,label='Single solve' if k==13 else None)
b.legend(loc='upper left',handletextpad=.15)
save(f,4)
# Planform and section increments
sec=data('geometry/sections.csv');assert len(sec)==242
e,y,x0,x1=(np.array([float(r[k])for r in sec])for k in ('eta','y_m','x01_m','x99_m'))
C=(x1-x0)/.98;front=x0-.01*C;back=x1+.01*C
cuts=[int(abs(e-d).argmin())for d in [.5,.715]]
assert cuts==[101,133]
S=[]
for l,c,r in [(.24,.38,.56),(.44,.61,.77),(.66,.83,.98)]:
 t=np.maximum(0,np.minimum((e-l)/(c-l),(r-e)/(r-c)))
 S.append(.0025995051401475682*C**2*(64/1001)*(10*t**3-15*t**4+6*t**5))
S=np.array(S);M=[]
for i,j in enumerate(cuts):
 A=np.stack([np.trapezoid(S[i:i+2,:j+1],x=y[:j+1]),np.trapezoid(S[i:i+2,j:],x=y[j:])])
 assert np.allclose(A,[[[.159674,.001768],[.001472,.046308]],[[.047536,.000677],[.00054,.016185]]][i],atol=5e-7,rtol=0)
 print('cut',e[j],y[j],A,A/A.sum(axis=1,keepdims=True));M.append(A)
print('peak stations, heights',e[np.argmax(S,axis=1)],S.max(axis=1),'ratio',S.max(axis=1)[0]/S.max(axis=1)[2])
f,(a,b)=plt.subplots(1,2,figsize=(6.18,2.65));f.subplots_adjust(.09,.185,.985,.861,.345)
title(a,'(a)  BWB102 half wing');title(b,'(b)  Section response per unit mode')
a.fill_between(e,front,back,facecolor='#DFECF3',edgecolor=blue,linewidth=1)
a.set_ylim(48,-3);a.set_ylabel('Chordwise coordinate (m)')
for i,h in enumerate(S):
 b.plot(e,h*1000,ls=['-','--','-.'][i],color=cs[i],label='Column '+str([3,14,25][i]),lw=1.45)
for ax in [a,b]:
 ax.set(xlim=(0,1),xticks=np.arange(0,1.01,.2),xlabel=r'Semispan fraction $\chi$')
 for j in cuts:ax.axvline(e[j],lw=.85,ls=(0,(3,2)),color='#5E7180',zorder=1)
for j,dx in zip(cuts,[-.015,.015]):a.text(e[j]+dx,4.7,str(j+1),ha='right' if dx<0 else 'left',fontsize=8.2,weight='bold')
b.set_ylim(0,S.max()*1140);b.set_ylabel(r'Area increment ($10^{-3}$ m$^2$)');b.legend(loc='upper right',facecolor='white',frameon=True,edgecolor='none',framealpha=.92)
save(f,'S4')

kn=[[sum(a<=F(153,2000)*(F(j*2,i-1)-1)<=b for j in range(i))for a,b in zip(u,v)]for i in knots]
assert [k[2]for k in kn]==[0,0,0,1] and min(kn[-1])==1
# Inverse estimates and paired decisions
E=data('measured/errors.csv');D=data('measured/decisions.csv');N=[64,512,4096,32768];NL=['64','512','4,096','32,768']
assert len(E)==16 and len(D)==128
paths=['p1.5','pure4','positive','moving']
labels=['Order 3/2','Pure quartic',r'Fixed $\eta=1/4$',r'$\eta=n^{-2/3}$']
f,axs=plt.subplots(2,2,figsize=(6.18,4.47),gridspec_kw={'height_ratios':[1.17,1]})
f.subplots_adjust(.106,.097,.978,.857,hspace=.645,wspace=.36)
for j,(key,title0,kind,sign,col) in enumerate(zip(['relative_ceiling','corrected_abs_ceiling'],['Leading integral','Phase correction'],['integral','corrected'],[1,-1],[blue,red])):
 a,b=axs[:,j];title(a,'('+('ab'[j])+')  '+title0)
 for q,g in enumerate(paths):
  sub=[r for r in E if r['model']==g];assert [int(r['n'])for r in sub]==N
  a.plot(range(4),[float(r[key])for r in sub],color=cs[q],marker='os^D'[q],ms=3.9,mfc='white',ls=['-','--','-.',':'][q],label=labels[q])
 a.set_yscale('log');a.set(ylim=(1e-8,1.7),xticks=range(4),xticklabels=NL,yticks=[10.**k for k in range(-8,1,2)],xlabel=r'Gap budget $n$')
 a.set_ylabel('Relative error bound' if not j else '')
 a.yaxis.set_minor_locator(NullLocator())
 z=[[sum(r[kind]!=r['truth']for r in D if int(r['signed_bp'])==sign*i and int(r['n'])==n)for i in (1,10,100,500)]for n in N]
 assert sum(map(sum,z))==(42,12)[j] and sum(r[kind]!=r['truth']for r in D)==sum(map(sum,z))
 print(kind,z)
 title(b,['(c)  False rejections','(d)  False acceptances'][j],False)
 heat(b,z,['0.01','0.1','1','5'],NL,col,4)
 if not j:b.set_ylabel(r'Gap budget $n$')
 b.set_xlabel(['Slack above midpoint (%)','Slack below midpoint (%)'][j])
f.legend(*axs[0,0].get_legend_handles_labels(),ncol=4,loc='upper center',bbox_to_anchor=(.51,1),columnspacing=1.45,fontsize=8)
save(f,8)
# Exact decomposition of total time in each of the four recorded runs
runs=data('repeated/runs.csv')
assert len(runs)==1024
delta=[];cum=[]
for i in range(1,5):
 rr=[r for r in runs if int(r['run'])==i]
 def dt(k,band=0,batch=8):
  return sum((1 if r['method']=='convex' else -1)*int(r[k])for r in rr if (not band or int(r['band'])==band)and int(r['batch'])<=batch)
 def work(band=0,batch=8):return dt('orbit_ns',band,batch)+dt('start_ns',band,batch)
 assert all(int(r['wall_ns'])==sum(int(r[k])for k in ['orbit_ns','start_ns','prep_ns'])for r in rr)
 d=[work(j)for j in N];assert sum(d)+dt('prep_ns')==dt('wall_ns')
 delta.append(d+[dt('prep_ns'),dt('wall_ns')])
 cum.append([[work(batch=j),-dt('prep_ns',batch=j)] for j in range(1,9)])
d=np.array(delta)/1e9;c=np.array(cum)/1e9
print('d minmax',d.min(axis=0),d.max(axis=0),'fraction',d[:,3]/d[:,:4].sum(axis=1))
assert (c[:,:4,0]<c[:,:4,1]).all() and (c[:,4:,0]>c[:,4:,1]).all()
f,(a,b)=plt.subplots(1,2,figsize=(6.18,2.55));f.subplots_adjust(.094,.191,.977,.854,wspace=.385)
title(a,'(a)  Recovery of preparation cost')
for j,tag in enumerate(['Search time saved','Extra preparation']):
 for r,v0 in enumerate(c):
  a.plot(range(1,9),v0[:,j],color=cs[j],ls=['-','--'][j],lw=.9,marker=['o','s'][j],ms=3,mfc='white',label=tag if r==0 else '')
a.set(xlabel='Completed batches',ylabel='Cumulative time (s)',ylim=(0,14),xticks=range(1,9))
a.legend(loc='upper left',fontsize=7.4)
title(b,'(b)  Search savings by budget band')
for i in range(4):
 b.plot(range(4),d[i,:4],ls='none',ms=4,color=teal,marker='o',mfc='none')
b.axhline(0,color=ink,lw=.65);b.set(xticks=range(4),xticklabels=NL,xlim=(-.34,3.34),ylim=(-1.25,14.8),xlabel='Band center',ylabel='Time saved (s)')
for j,x in enumerate(np.median(d[:,:4],axis=0)):
 b.text(j,x+.8,('%+.3f'%x).replace('-','−'),ha='center',fontsize=7.55)
save(f,'S2')
# Actual starts. The numerators use the exact doubled bracket midpoints.
seeds=data('seed_checks.csv')
assert len(seeds)==128
raw={(r['eta'],r['n']):r for r in seeds}
zz=[]
for r in runs:
 if r['method']!='phase':continue
 q=raw[r['eta'],r['n']]
 assert [q[t]for t in ['seed','lo','hi']]==[r[t]for t in ['init1','low','high']]
 if r['run']!='1':continue
 n=int(r['n']);b=int(r['band']);s=int(q['seed']);l=int(q['lo']);h=int(q['hi']);d=int(q['delta'])
 assert h==l+1 and (s>h if d==0 else s<l) and int(q['first'])==n+d
 zz.append((['frac','quartic','fixed','band'].index(r['model']),N.index(b),n,float(n*abs(F(2*s,l+h)-1)),d))
assert collections.Counter(r[-1]for r in zz)=={0:16,1:104,2:8}
f,(a,b)=plt.subplots(1,2,figsize=(6.18,2.96));f.subplots_adjust(.092,.159,.979,.79,wspace=.342)
title(a,'(a)  Scaled initial error')
for j in range(4):
 for k in range(4):
  group=sorted([r for r in zz if r[0:2]==(j,k)])
  assert len(group)==8 and len({r[4]for r in group})==1
  g=[x[3]for x in group];center=k+(j-1.5)*.20
  a.vlines(center,min(g),max(g),color=cs[j],lw=1.05)
  a.hlines([min(g),max(g)],center-.041,center+.041,color=cs[j],lw=.75)
  a.scatter(center,st.median(g),s=14,marker='os^D'[j],fc='white',ec=cs[j],lw=.95,zorder=4,label=['Order 3/2','Pure quartic',r'Fixed $\eta=1/4$','Band-specific'][j]if k==0 else None)
a.set_yscale('log');a.set(xticks=range(4),xticklabels=NL,xlim=(-.51,3.51),ylim=(9e-6,3.5),xlabel='Band center',ylabel=r'$n\, |s_n / m_n - 1|$')
title(b,'(b)  Extra steps to first arrival',False)
z=[[next(r[-1]for r in zz if r[:2]==(j,k))for k in range(4)]for j in range(4)]
print('extra steps',z)
heat(b,z,NL,['3/2','Quartic',r'$\eta=1/4$','By band'],blue,2);b.set_xlabel('Band center')
for j,col in enumerate(cs):b.get_yticklabels()[j].set_color(col)
f.legend(*a.get_legend_handles_labels(),ncol=4,loc='upper center',bbox_to_anchor=(.5,1),columnspacing=1.15,fontsize=8,markerscale=1.1,handletextpad=.1)
save(f,'S3')
print('PASS')
