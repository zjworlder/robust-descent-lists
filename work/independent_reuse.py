"""Check reported endpoints via remaining distance, using no trajectory code from the solver."""
from pathlib import Path
from math import isqrt
from fractions import Fraction as Q
from collections import Counter,defaultdict
import sys,csv,json
base=Path(__file__).resolve().parent
Z=10**22; S=10**57
def need(cond,*msg):
 if not cond:raise ArithmeticError(msg)
def read(p):return list(csv.DictReader(p.read_text().splitlines()))
def distance(n,eta,d,step):
 # d is the threshold-grid index. step=1 rounds distance down, 0 up.
 rem=S
 h=d*(S//Z)
 if eta is not None:
  # G=(x^2/2+eta)x^2. Write eta as 0 or 1/2^k.
  div=eta.denominator
  constant=2*S**2*eta.numerator;den=2*S**3*div
 for i in range(n):
  u=S//2-rem
  if eta is None:inc=isqrt(abs(u)**3*S)//(2*S)
  else:
   t=u*u
   inc=(div*t+constant)*t//den
  rem-=h+inc+step
  if rem<=0:break
 return rem,i+1
def verify(path):
 raw=read(path/'runs.csv')
 need(len(raw)==1024 and 'end' in json.loads((path/'env.json').read_text()))
 old=read(base/'contact/uniform.csv');prev={(x['eta'],int(x['n'])) for x in old}
 phases={x['eta']:(Q(x['phase_lo']),Q(x['phase_hi'])) for x in old}
 stored={};keys={};sol={};timing=Counter();cache=Counter();seen=Counter();witness=[]
 offsets=[-1,1,3,-3,-5,5,7,-7]
 for row in raw:
  i,b,j,k,m,n,first,miss,l,h,calls,pairs,prep,init,search,wall,cpu=[int(row[t]) for t in 'run batch offset index band n first miss low high calls pairs prep_ns start_ns orbit_ns wall_ns cpu_ns'.split()]
  eta=row['eta'];tag=row['method'];model=row['model']
  need(1<=b<=8 and 1<=i<=4 and 0<=k<16 and tag in ('phase','convex'))
  need(offsets[b-1 if i<3 else 8-b]==j and m==[64,512,4096,32768][k%4] and n==m*(64+j)//64)
  need(model==('frac','quartic','fixed','band')[k//4])
  need(eta==['None','0','1/4',['1/16','1/64','1/256','1/1024'][k%4]][k//4])
  need(first==int((i-1+b+k)%2==(tag=='phase')))
  need((eta,n) not in prev and h==l+1 and 0<l<h<=Z and calls>0 and 0<pairs<=n*calls)
  need(prep+init+search==wall and min(prep,init,search,cpu)>=0 and wall>0)
  need(int(miss)==int((i,tag,eta) not in stored))
  val=Q(row['cached1']),Q(row['cached2'])
  need(stored.setdefault((i,tag,eta),val)==val)
  if tag=='phase':need(val==phases[eta])
  else:need(0<=int(row['init1'])<=l<h<=int(row['init2'])<=Z)
  need(keys.setdefault((eta,n,tag),(calls,pairs,row['init1'],row['init2']))==(calls,pairs,row['init1'],row['init2']))
  need(sol.setdefault((eta,n),(l,h))==(l,h))
  seen[i,b,k,tag]+=1;timing[eta,n,tag]+=first;cache[i,tag]+=miss
 need(len(seen)==1024 and len(sol)==128 and len(keys)==256)
 need(set(timing.values())=={2} and len(cache)==8 and set(cache.values())=={7})
 for (name,n),(l,h) in sol.items():
  eta=None if name=='None' else Q(name)
  fail,steps=distance(n,eta,l,1)
  success,arrival=distance(n,eta,h,0)
  need(fail>0 and steps==n and success<=0 and arrival==n,name,n)
  witness.append([name,n,l,h,fail,success,arrival])
 print('PASS 1024 solves, 128 adjacent brackets, 256 signs, 56 cache fills, order, prior exclusion and counters checked',flush=True)
 print('minimum endpoint margins in units of 1e-57',min(x[4] for x in witness),min(-x[5] for x in witness))
 if '--record' in sys.argv and not (path/'witness.csv').exists():
  with (path/'witness.csv').open('x',newline='') as f:
   w=csv.writer(f,lineterminator='\n');w.writerow('eta n lower upper lower_distance_min upper_distance_max hit'.split());w.writerows(witness)
 if (path/'witness.csv').exists():
  need([list(x.values()) for x in read(path/'witness.csv')]==[list(map(str,r)) for r in witness])
 return raw
if __name__=='__main__':verify(Path(sys.argv[1]) if len(sys.argv)>1 else base/'repeated')
