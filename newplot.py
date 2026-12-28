"""Storage by observation overlap for the two-matrix test."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from fractions import Fraction as Q
from matplotlib.colors import ListedColormap
p=Path(__file__).resolve().parent
rows=list(csv.DictReader((p/'correlated.csv').read_text().splitlines()))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':'#18334a','axes.labelcolor':'#18334a','xtick.color':'#18334a','ytick.color':'#18334a'})
fig,axes=plt.subplots(2,1,figsize=(8,4.5))
col=['#09756d','#3269a1','#f2d7c9']
for i,(ax,t) in enumerate(zip(axes,['3/5','5/8'])):
 grid=[]
 for h in [Q(2,5),Q(1,2),Q(3,5)]:
  vals=[r['full_list'] for r in rows if r['probe']=='1/2' and Q(r['error'])/Q(r['probe'])==h and r['threshold']==t]
  grid.append([['1','2','inf'].index(v)for v in vals])
 ax.imshow(grid,cmap=ListedColormap(col),vmin=0,vmax=2,aspect='auto')
 for j,row in enumerate(grid):
  for k,c in enumerate(row):ax.text(k,j,['1','2','×'][c],color='white' if c<2 else '#8e3c29',ha='center',va='center',weight='bold',fontsize=11)
 ax.set_title(['(a) Regret bound active at equality    '+r'$\tau=3/5$','(b) Strict gain test active at equality    '+r'$\tau=5/8$'][i],loc='left',fontsize=10,weight='bold',pad=7)
 ax.set_xticks(range(9),['9/20','1/2','11/20','3/5','37/60','31/50','5/8','16/25','2/3'])
 ax.set_yticks(range(3),['0.4','0.5','0.6']);ax.set_ylabel(r'$\nu / \sigma$')
 ax.set_xticks([j+.5 for j in range(8)],minor=True);ax.set_yticks([.5,1.5],minor=True)
 ax.grid(which='minor',color='white',lw=1.3)
 ax.tick_params(which='both',length=0,pad=5)
 for sp in ax.spines.values():sp.set_visible(False)
axes[-1].set_xlabel('Gain of the third direction, c')
fig.legend(handles=[Patch(fc=c,label=v)for c,v in zip(col,['One direction','Two directions','Incompatible report'])],loc='lower center',ncol=3,frameon=False)
fig.subplots_adjust(hspace=.72,top=.91,bottom=.22,right=.98,left=.10)
fig.savefig(p/'plots'/'Extra.png',dpi=400)
