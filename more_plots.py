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
