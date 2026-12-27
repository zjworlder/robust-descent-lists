from pathlib import Path
from fractions import Fraction as Q
import csv,io,collections,statistics,hashlib,itertools
from math import isqrt
p=Path(__file__).resolve().parent
data=p/'work'/'repeated'
def read(name):return list(csv.DictReader((data/name).read_text().splitlines()))
def need(x,*t):
 if not x:raise ArithmeticError(*t)
def charge(R,key):return sum(int(x[key])for x in R)
def evaluate(B):
 # Independent first-passage test; both directed bounds must first arrive on the same update.
 n=int(B['n']);a=B['eta'];m=int(B['init1'])
 if a!='None':
  lam=Q(a);v=lam.numerator;d=lam.denominator
 results=[]
 for scale in [10**50,10**66]:
  half=scale//2;tick=scale//10**22
  low=high=-half;step=m*tick
  for i in range(1,n+101):
   if a=='None':
    yl=isqrt(abs(low)**3//(4*scale));yh=isqrt(abs(high)**3//(4*scale))
   else:
    yl=(low**4*d+2*low**2*v*scale**2)//(2*d*scale**3)
    yh=(high**4*d+2*high**2*v*scale**2)//(2*d*scale**3)
   low+=step+yl;high+=step+yh+1
   if high>=half:
    need(low>=half,n,a);results.append(i);break
 need(len(results)==2 and results[0]==results[1])
 lo,hi=int(B['low']),int(B['high'])
 need(m<lo or m>hi)
 need((results[0]<=n)==(m>hi))
 return [a,n,m,lo,hi,results[0],results[0]-n]
rr=read('runs.csv');need(len(rr)==1024)
ar=read('ablation.csv')
M={};sol={};prefix=[]
for x in rr:
 k=x['eta'],x['n'];v=x['low'],x['high'];need(sol.setdefault(k,v)==v)
 if x['method']=='phase':need(M.setdefault(k,x)['init1']==x['init1'])
for x in ar:need(sol[x['eta'],x['n']]==(x['low'],x['high']))
for i in range(4):
 t=rr[i*256:i*256+256];r=[]
 for j in range(1,9):
  a,b=[[x for x in t[:j*32]if x['method']==tag] for tag in ('convex','phase')]
  tc,tp=[sum(charge(Q0,w)for w in ['prep_ns','start_ns','orbit_ns'])for Q0 in (a,b)]
  need((tp<tc)==(j>=5));need(len(a)==len(b)==j*16)
  r.append((tc,tp))
 prefix.append(r)
for j in range(8):
 q=[v[j] for v in prefix];A,B=zip(*q);sav=[100*(1-b/a)for a,b in q]
 print(j+1,*(round(v,5) for v in [statistics.median(A)/1e9,statistics.median(B)/1e9,min(sav),max(sav)]))
out=[evaluate(t)for t in M.values()];need(len(out)==128)
for j in (64,512,4096,32768):
 g=[r for r in out if j*57<=r[1]*64<=j*71]
 print(j,len(g),collections.Counter(t[-1]for t in g),collections.Counter(t[0] for t in g if t[-1]!=0))
print('all',collections.Counter(t[-1]for t in out))
print('by profile',collections.Counter((t[0],t[-1]) for t in out))
print('non-neighbors',[(z[0],z[1],z[-1]) for z in out if z[-1] not in (0,1)])
with (p/'seed_checks.csv').open('w',newline='')as f:
 w=csv.writer(f);w.writerow('eta n seed lo hi first delta'.split());w.writerows(out)
print('PASS')
