"""Run beside work/repeated/summary.json or inside Online Resource 2 with python reuse_plot.py."""
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import MultipleLocator
from pathlib import Path
import json,statistics
p=Path(__file__).resolve().parent
if (p/'work').exists():p=p/'work'
r=json.loads((p/'repeated/summary.json').read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.right':False,'axes.spines.top':False})
f,(a,b)=plt.subplots(1,2,figsize=(7.55,3.12),gridspec_kw={'width_ratios':[1.2,1]})
f.subplots_adjust(left=.09,right=.98,bottom=.19,top=.82,wspace=.44)
for ax in (a,b):
 ax.spines['left'].set_color('#7d8790');ax.spines['bottom'].set_color('#7d8790')
 ax.tick_params(length=2,color='#7d8790')
 ax.set_axisbelow(True)
 ax.grid(axis='y',color='#d9dfe5',linewidth=.6)
 ax.axhline(0,color='#69737b',linewidth=.9)
for start,style,marker,c,label in ((0,'-','o','#174D73','Forward'),(2,'--','s','#B3502A','Reverse')):
 vals=[[item['convex']['wall'][j]-item['phase']['wall'][j] for j in range(start,start+2)] for item in (r[str(i)] for i in range(1,9))]
 ys=[sum(w)/2 for w in vals];errs=[abs(x-y)/2 for x,y in vals]
 a.errorbar(range(1,9),ys,yerr=errs,color=c,linestyle=style,marker=marker,markerfacecolor='white',markersize=4,capsize=2,lw=1.25,label=label)
a.set_xticks(range(1,9));a.set_xlabel('Completed batches');a.set_ylabel('Time saved by phase (s)')
a.legend(frameon=False,loc='upper left',fontsize=8)
a.set_title('(a)  Cumulative wall time difference',loc='left',fontsize=9.4,pad=9)
for i,k in enumerate(['frac','quartic','fixed','band']):
 g=r[k];v=[x-y for x,y in zip(g['convex']['wall'],g['phase']['wall'])]
 b.bar(i,statistics.median(v),width=.57,color='#174D73' if min(v)>0 else '#B3502A')
 b.plot([i,i],[min(v),max(v)],lw=1.1,color='black')
 b.plot([i,i],[min(v),max(v)],marker='_',color='black',ms=6)
b.set_xticks(range(4),['Order\n1.5','Pure\nquartic','Fixed\n1/4','By\nband'])
b.set_ylabel('Time saved by phase (s)')
b.set_title('(b)  Contributions after eight batches',loc='left',fontsize=9.4,pad=9)
f.savefig(p/'Fig9.png',dpi=365,facecolor='white',bbox_inches='tight',pad_inches=.05)
