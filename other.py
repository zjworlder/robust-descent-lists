from pathlib import Path
import csv,json,io,zipfile,sys
from fractions import Fraction as F
base=Path(__file__).resolve().parent
P=base/'plots'
P.mkdir(exist_ok=True)
H=base/'work/boxes'
A=base/'work/contact'
def txt(p):return p.read_text(encoding='utf-8-sig')
def js(p):return json.loads(txt(p))
def rows(p):return list(csv.DictReader(txt(p).splitlines()))
def chk(x,*args):assert x,args
import subprocess
if not sys.argv[1:]:
 for key in ['1','S1','6','7','3','9']:
  subprocess.run([sys.executable,'-I','-B','-X','utf8',__file__,key],check=True)
 print('PASS')
if sys.argv[1:]==['1']:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    from matplotlib.ticker import FixedLocator
    from matplotlib.patches import Rectangle
    ink='#172e45'
    muted='#5e7082'
    grid='#d1dfe4'
    cols=['#186681','#8162a5','#007664']
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,'axes.edgecolor':grid})

    entries={int(x['i']):x for x in csv.DictReader(zipfile.ZipFile(H/'previous.zip').read('menu_certificates.csv').decode('utf-8-sig').splitlines())}
    fig,axs=plt.subplots(1,2,figsize=(8.5,3.18))
    fig.subplots_adjust(left=.109,right=.978,top=.77,bottom=.245,wspace=.37)
    for j,(i,ax) in enumerate(zip([683,343],axs)):
        row=entries[i]
        def get(k):return float(F(row[k]))*1000
        ax.set_xlim(-50,50)
        ax.set_ylim(-.67,2.76)
        ax.set_xticks([-40,-20,0,20,40])
        ax.set_yticks([2,1,0],['Left','Center','Right'])
        ax.set_axisbelow(True);ax.grid(axis='x',lw=.58,color=grid,ls=':')
        for k in ['top','right','left']:ax.spines[k].set_visible(False)
        ax.tick_params(axis='both',length=0,pad=4,labelsize=8.6)
        xi=[get('first')]+([get('second')] if j else [])
        ax.set_title(('(a)  Two choices' if j==0 else '(b)  Three choices')+'   ·   '+row['seed'],loc='left',fontsize=10.4,fontweight='bold',pad=23,color=ink)
        for t in xi:
            ax.axvspan(t-6,t+6,color='#e6eef2',zorder=-3)
            ax.axvline(t,color=muted,lw=.9,ls='--',zorder=3)
            ax.text(t,2.89,format(t,'+.2f'),ha='center',va='bottom',fontsize=8.3,color=muted)
        slots=[(-50,get('left_before')),(get('center_after'),get('center_before')),(get('right_after'),50)]
        for k,(a,b) in enumerate(slots):
            y=2-k
            if k==1 and not j:
                ax.text(0,1,'Unused',fontsize=8.6,ha='center',va='center',color=muted)
                continue
            ax.add_patch(Rectangle((a,y-.14),b-a,.28,fc=cols[k],ec='none',zorder=2))
            for t in [a,b]:
                if abs(t)<50:ax.plot(t,y,'o',mfc='white',mec=cols[k],markersize=5,mew=1.25,zorder=4)
        ax.set_xlabel('Directional contrast  (× 10⁻³)',labelpad=6)
    fig.text(.526,.025,'Shading spans ±6 around each cutoff. Bars show sufficient true contrasts.',color=muted,ha='center',fontsize=8.7)

    fig.savefig(P/'Fig1.png',dpi=335,facecolor='white')
if sys.argv[1:]==['S1']:
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.25,'axes.labelsize':8.3,
        'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8198a9',
        'text.color':'#173348','axes.labelcolor':'#173348','xtick.color':'#25455c',
        'ytick.color':'#25455c','pdf.fonttype':42,'mathtext.fontset':'dejavusans',
        'axes.linewidth':.65,'xtick.major.width':.65,'ytick.major.width':.65})
    def f(v):return float(F(v))
    q=next(a for a in csv.DictReader(txt(H/'sides.csv').splitlines()) if a['exception']=='1')
    c=js(H/'algebra.json')
    r=c['root']
    T=f(r['n_lower'])+f(r['n_upper'])
    U=(f(r['U_lower'])+f(r['U_upper']))/2
    W=f(r['W']);t=f(q['theta']);w=f(q['w']);x=f(q['x0'])
    grid=[i*1e-5 for i in range(301)]
    xaxis=[p*1000 for p in grid]
    upper=[1000*(x+(1-x/(1-t))*p/(w+p/(1-t))) for p in grid]
    lower=[1000*((T+3*p)/(U-3*p/t+W)-.02/(U-3*p/t)) for p in grid]
    ink='#164466';rose='#b94d17';green='#04796d'
    fig=plt.figure(figsize=(6.52,3.10))
    a=fig.add_axes([.086,.216,.366,.563]);b=fig.add_axes([.595,.216,.373,.563])
    for ax in (a,b):
        ax.grid(axis='y',color='#dbe3e8',lw=.62);ax.set_axisbelow(True)
    fig.text(.013,.91,'(a)  Two incompatible reports',fontsize=9.55,weight='bold')
    fig.text(.533,.91,'(b)  Responses in the construction',fontsize=9.55,weight='bold')
    a.fill_between(xaxis,upper,lower,color='#fae6d9',alpha=.85)
    a.plot(xaxis,lower,c=rose,lw=1.6,label='Minimum for regret')
    a.plot(xaxis,upper,c=ink,lw=1.6,ls='--',label='Strict ceiling for gain')
    a.set(xlim=(0,3.08),ylim=(15,51),xticks=[0,1,2,3],yticks=[16,24,32,40,48],
          xlabel=r'Report offset $\zeta$  ($10^{-3}$)',ylabel=r'Shift $x$  ($10^{-3}$)')
    a.legend(loc='upper left',frameon=False,fontsize=7.45,borderaxespad=.15,handlelength=1.8)
    counts=next(v['frequencies'] for v in c['counts'] if v['nu']=='33/2000')
    nx=[int(k) for k in counts];ny=list(counts.values())
    b.bar(range(len(nx)),ny,color=[green if k==3 else ink for k in nx],width=.68)
    b.set(xlim=(-.66,len(nx)-.34),ylim=(0,77),yticks=[0,20,40,60],xticks=range(len(nx)),xticklabels=nx,
        xlabel='List size',ylabel='Boxes (out of 82)')
    for j,n in enumerate(ny):
        b.text(j,n+1.3,str(n),ha='center',va='bottom',fontsize=8.15,weight='bold')
    fig.text(.087,.817,'Critical box  ·  seed 820085',fontsize=8.0)
    fig.text(.596,.817,r'Absolute contrast error  $\nu=0.0165$',fontsize=8.0)

    fig.savefig(P/'FigS1.png',dpi=460)
if sys.argv[1:]==['6']:
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.ticker as tick
    from fractions import Fraction as F
    def create():
        mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.unicode_minus':True})
        fig,axs=plt.subplots(1,2,figsize=(9.8,3.24))
        fig.subplots_adjust(left=.089,right=.983,bottom=.23,top=.79,wspace=.36)
        data=js(base/'work/geometry/wing_certificates.json')['1_station']['cases']
        for ax,bag,c,title in zip(axs,[data[-1],data[-2]],['#225789','#006956'],['(a)  Fixed sum   ·   4 directions','(b)  Independent   ·   5 directions']):
            obs=bag['obstruction'];n=len(obs)
            ax.set_xlim(-.084,.084);ax.set_ylim(-.6,n-.4)
            ax.axvline(0,color='#899ca9',lw=.8,zorder=0)
            ax.set_xticks([-.08,-.04,0,.04,.08])
            ax.xaxis.set_major_formatter(tick.FormatStrFormatter('%.2f'))
            ax.set_yticks(range(n),[f"{float(F(w['y'])):+.4f}" if float(F(w['y']))!=0 else '0' for w in obs])
            ax.set_title(title,loc='left',fontsize=11.2,fontweight='bold',color=c,pad=12)
            for j,w in enumerate(obs):
                lo=float(w['lo']);hi=float(w['hi'])
                ax.plot([lo,hi],[j,j],c=c,lw=4,solid_capstyle='butt')
                ax.plot([lo,hi],[j,j],marker='|',mew=1.6,ms=11,c=c,lw=0)
                if j:
                    pos=(lo+float(obs[j-1]['hi']))/2
                    ax.plot([pos]*2,[j-1-.24,j+.24],lw=.95,c='#ac571a',ls=(0,(2,2)))
            for s in ['top','right','left']:ax.spines[s].set_visible(False)
            ax.spines['bottom'].set_color('#9cabb2')
            ax.tick_params(axis='y',length=0,pad=4,labelsize=9.4)
            ax.tick_params(axis='x',length=3,color='#9cabb2',labelsize=9.3)
            ax.set_xlabel('Shift from equal allocation',labelpad=6,fontsize=10)
            ax.set_axisbelow(True)
            ax.grid(axis='y',color='#e4eaed',linewidth=.8)
        axs[0].set_ylabel('Witness report',labelpad=5,fontsize=10)

        fig.savefig(P/'Fig6.png',dpi=240)
    create()
if sys.argv[1:]==['7']:
    import matplotlib as mpl
    mpl.use('Agg')
    from matplotlib import pyplot as plt
    mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a1b1bc','axes.labelcolor':'#233c50','text.color':'#142e41','xtick.color':'#3a5469','ytick.color':'#3a5469'})
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.5,3.7))
    fig.subplots_adjust(left=.084,bottom=.20,right=.98,top=.84,wspace=.28)
    for a in [ax,bx]:
        a.set_xlabel(r'$k$   for slack $e=10^{-k}$')
        a.grid(axis='y',color='#d6e1e4',linewidth=.75);a.set_axisbelow(True)
        a.set_xticks(range(2,7))
    for model,eta,col,mark,label in [('linear','0','#243c59','o','1'),('p2','1/1000','#047b76','s','2'),('p4','1/100','#b95726','D','4'),('p6','1/4','#7552a0','^','6')]:
        for a,file,field,key,lab in [(ax,'counts.csv','model',model,r'$p=$'+label),(bx,'crossover.csv','eta',eta,r'$\eta=$'+str(float(__import__('fractions').Fraction(eta))).rstrip('0').rstrip('.') if eta!='0' else r'$\eta=0$')]:
            z=[int(r['directions']) for r in rows(A/file) if r[field]==key and int(r['k'])<=6]
            chk(len(z)==5,'series')
            a.semilogy(range(2,7),z,marker=mark,c=col,ms=5.5,label=lab,lw=2,markeredgecolor='white',markeredgewidth=.6)
    ax.set_ylabel('Minimum directions')
    for a,title in [(ax,'A   Pure contacts'),(bx,'B   Quartic with a quadratic term')]:
        a.set_title(title,weight='bold',fontsize=12,loc='left',pad=12)
        a.set_ylim(8,520000)
        a.legend(loc='upper left',frameon=False,fontsize=10,ncol=2,columnspacing=1.0,handlelength=1.4,handletextpad=.5)

    fig.savefig(P/'Fig7.png',dpi=230)
if sys.argv[1:]==['3']:
    from pathlib import Path
    import csv,io,zipfile,math
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    from collections import Counter
    p=Path(__file__).resolve().parent
    def rows(f):return list(csv.DictReader((p/'work'/f).read_text(encoding='utf8').splitlines()))
    g=rows('allocation.csv')
    d=Counter(int(x['count']) for x in rows('measured/bench.csv') if x['repeat']=='0' and x['radius']=='0.0165')
    assert sum(d.values())==82 and sum(k*v for k,v in d.items())==271
    root=(.01652470598255+.016524705982555)/2
    x=[-math.log10(root-float(r['radius'])) for r in g]
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9.2,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
    fig,(a,b)=plt.subplots(1,2,figsize=(7.3,2.85),gridspec_kw={'width_ratios':[1,1.33]})
    fig.subplots_adjust(left=.073,right=.987,bottom=.22,top=.83,wspace=.295)
    for ax in (a,b):
     ax.set_axisbelow(True);ax.grid(axis='y',color='#dbe2e6',lw=.55)
     ax.tick_params(axis='both',length=0,pad=5,labelsize=8.7)
     ax.spines['bottom'].set_color('#98A6AD')
    a.set_title(r'(a)  List lengths at $\nu=0.0165$',loc='left',fontsize=10.1,pad=9)
    a.set_xticks(range(2,10));a.set_ylim(0,74);a.set_yticks([0,20,40,60])
    a.set_ylabel('Number of boxes');a.set_xlabel('Minimum directions')
    a.bar(range(2,10),[d[k] for k in range(2,10)],color=['#205472']*7+['#b14c22'],width=.73)
    for k in range(2,10):a.text(k,d[k]+1,str(d[k]),ha='center',fontsize=8)
    b.set_title('(b)  Sensitivity of the maximum',loc='left',fontsize=10.1,pad=9)
    for key,mark,col,name in [('cap','o','#b14c22','All 82 boxes'),('cap_excluding_820085','x','#205472','Other 81 boxes')]:
     b.plot(x,[int(i[key]) for i in g],marker=mark,markersize=5.1,markerfacecolor='none',markeredgewidth=1.1,ls='none',c=col,label=name)
    b.set_xticks([2,4,6,8,10]);b.set_ylim(.5,23.7);b.set_yticks([2,6,10,14,18,22]);b.set_ylabel('Maximum length')
    b.set_xlabel(r'$-\log_{10}(N_{\mathrm{mid}}-\nu)$')
    b.legend(loc='upper left',frameon=False,fontsize=8.2,handletextpad=.3,borderaxespad=0)

    fig.savefig(P/'Fig3.png',dpi=225,bbox_inches='tight',pad_inches=.04)
if sys.argv[1:]==['9']:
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
    f.savefig(P/'Fig9.png',dpi=365,facecolor='white',bbox_inches='tight',pad_inches=.05)

