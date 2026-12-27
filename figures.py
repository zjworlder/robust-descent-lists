import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cert import *
from verify import rows,cs
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
import numpy as np
O=W/'plots';O.mkdir(exist_ok=True)
blue,red,ink='#174E79','#B64013','#172B3E'; colors=[blue,red]
mpl.rcParams.update({'font.family':'Arial','font.size':8.3,'axes.labelsize':8.45,'axes.titlesize':9.2,'axes.titleweight':'bold','axes.titlepad':7,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#405162','xtick.color':ink,'ytick.color':ink,'xtick.labelsize':7.7,'ytick.labelsize':7.7,'xtick.major.size':2.4,'ytick.major.size':2.4,'mathtext.fontset':'stix','legend.fontsize':7.7,'legend.frameon':False,'legend.handlelength':2.4,'legend.borderaxespad':.25,'legend.labelspacing':.32,'lines.linewidth':1.35,'axes.axisbelow':True})
def save(f,k):
 f.savefig(O/f'Fig{k}.png',dpi=520,facecolor='white')
 im=Image.open(O/f'Fig{k}.png');im.thumbnail((980,970));im.save(W/f'preview{k}.png')
 plt.close(f)
def title(a,t):
 a.set_title(t,loc='left');a.grid(axis='y',color='#DBE1E6',lw=.49)
def val(a,t,b):
 x,h=raw(a,t,b);l,u=root(h)
 assert u-l<=F('1e-40')
 return x-(l+u)/2
def group(ax,x,y,b,**kw):
 return ax.plot(x,y,color=colors[b],ls=['-','--'][b],**kw)
f,((a,b),(k,g))=plt.subplots(2,2,figsize=(6.18,4.95))
f.subplots_adjust(left=.095,bottom=.09,right=.974,top=.863,hspace=.555,wspace=.334)
title(a,'(a)  Admissible multipliers')
a.fill([-.12,0,.12,0],[1,1.12,1,.88],fc='#FAE8DF',ec=red,ls='--',lw=1.45)
a.plot([-.12,.12],[1,1],color=blue,lw=1.8)
a.plot([.06,.06],[.94,1.06],color=ink,lw=1.05,ls=':')
a.scatter([.06,.06],[.94,1.06],s=12,fc='white',ec=red,zorder=4)
a.scatter([.06],[1],s=15,color=blue,zorder=4)
a.text(.077,1.097,r'$t=0.06$',ha='center',size=7.8)
a.set(xlim=(-.128,.128),ylim=(.87,1.13),xticks=[-.12,-.06,0,.06,.12],yticks=[.88,.94,1,1.06,1.12],ylabel=r'Mean multiplier $m$',xlabel=r'Half-difference $t$')
title(b,'(b)  Common shifts at a given report')
c,d=pair(1);K=(c+d)/2;noise=F('.0165')
D1=[(K*r+noise)*i/300 for i in range(-300,301)]
for j in (0,1):
 w=[]
 for y in D1:
  lo=max(-r,(y-noise)/K);hi=min(r,(y+noise)/K)
  w.append(-val(c,hi,j)-val(d,-lo,j))
 group(b,list(map(float,D1)),np.array(list(map(float,w)))*1000,j)
 print('width, center and at .06K',j,float(w[300]),float(-val(c,F('.06')+noise/K,j)-val(d,-F('.06')+noise/K,j)),min(map(float,w)))
b.set(xlabel=r'Reported contrast $y$',ylabel=r'Shift width ($\times 10^{-3}$)',xlim=(-.14,.14),xticks=[-.12,-.06,0,.06,.12],ylim=(0,47))
title(k,'(c)  Exact direction budgets')
k.axvline(.0165,ls=':',lw=1.1,color=ink)
for j in (0,1):
 rr=[v for v in rows('limits.csv') if v['pair']=='1' and int(v['model'])==j and float(v['lo'])<.032]
 xs=[(float(v['lo'])+float(v['hi']))/2 for v in rr];ys=[int(v['K'])for v in rr]
 for i,x in enumerate(xs+[.032]):
  group(k,[([0]+xs)[i],x],[i+3,i+3],j,lw=1.5)
  if x!=.032:
   k.vlines(x,i+3,i+4,color=colors[j],lw=.66,ls=':')
   k.plot(x,i+3,'o',color=colors[j],ms=3.35)
   k.plot(x,i+4,'o',color=colors[j],mfc='white',ms=3.35)
 k.scatter([.0165],[4+j],marker='D',s=14,color=colors[j],edgecolor='white',lw=.45,zorder=5)
k.text(.0157,10.5,r'$\nu=0.0165$',ha='right',size=8)
k.set(xlabel=r'Error radius $\nu$',ylabel=r'Minimum length $L$',xticks=[0,.008,.016,.024,.032],xticklabels=['0','0.008','0.016','0.024','0.032'],yticks=[3,5,7,9,11],xlim=(-.0003,.03245),ylim=(2.55,11.5))
title(g,'(d)  Approach to each critical error')
for j in (0,1):
 obs=[v for v in rows('passage.csv') if v['pair']=='1' and int(v['model'])==j and v['input'][0]=='k']
 lim=float(cs['1'+str(j)]['coef'])
 g.axhline(lim,color=colors[j],lw=.95,ls=':')
 group(g,range(3,8),[float(v['scaled'])for v in obs],j,marker=['o','s'][j],ms=4,mfc='white')
 g.text(3.05,lim+.25 if not j else lim-.66,format(lim,'.3f'),color=colors[j],size=7.8)
g.set(xlabel=r'Exponent $k$ in $\nu=\nu_0-10^{-k}$',ylabel=r'$L\sqrt{\nu_*-\nu}$',xticks=range(3,8),ylim=(0,7.55))
for j,label in enumerate(['Fixed sum','Independent multipliers']):group(a,[],[],j,label=label)
f.legend(*a.get_legend_handles_labels(),ncol=2,loc='upper center',bbox_to_anchor=(.525,1),fontsize=8.55)
save(f,5)
# The residual uses no numerical inverse, including at branch switches.
f,axs=plt.subplots(1,2,figsize=(6.18,2.48));f.subplots_adjust(.107,.2,.982,.851,.33)
for i,a in enumerate(axs,1):
 c,d=pair(i)
 title(a,'('+('ab'[i-1])+')  '+['Columns 3 and 14','Columns 14 and 25'][i-1])
 for j in (0,1):
  obj=cs[f'{i}{j}'];h=F(obj['gap']);z0=F(obj['z'])
  zz=[-r+(2*r-h)*k/800 for k in range(801)]+[z0];zz.sort()
  yy=[-val(c,z+h,j)-val(d,-z,j) for z in zz];assert min(yy)>0
  group(a,list(map(float,zz)),[float(x)*1000 for x in yy],j)
  a.scatter(float(z0),0,s=22,marker='so'[1-j],color=colors[j],zorder=4)
 a.axhline(0,lw=.55,color=ink)
 a.set(xlabel=r'Lower contrast parameter $z$',xticks=[-.12,-.08,-.04,0,.04],xlim=(-.124,.045),ylim=(-.17,3.35))
 if i==1:a.set_ylabel(r'Remaining shift width ($\times 10^{-3}$)')
save(f,'S5')
print('PASS')
