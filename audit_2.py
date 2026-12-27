from pathlib import Path
import csv,hashlib,re,sys,math,collections
from fractions import Fraction as F
from statistics import median
p=Path(__file__).resolve().parent
y=p/'work';d=y/'repeated'
def rows(f):return list(csv.DictReader(f.read_text().splitlines()))
def require(b):
 if not b:raise ArithmeticError()
def dig(f):return hashlib.sha256(f.read_bytes()).hexdigest()
for l in (y/'CONTENTS.sha256').read_text().splitlines():
 h,k=l.split('  ');require(dig(y/k)==h)
z=rows(p/'seed_checks.csv')
a=rows(d/'runs.csv')
for row in z:
 n=int(row['n']);e=int(row['seed']);eta=row['eta'];k=int(row['first'])
 S=10**59;u=S//2
 if eta!='None':c=F(eta)
 for up in [0,1]:
  x=S
  for j in range(k):
   r=u-x
   if eta=='None':dy=math.isqrt(abs(r)**3*S)//(2*S)
   else:
    f=r*r;dy=f*(c.denominator*f+2*S*S*c.numerator)//(2*c.denominator*S**3)
   x-=e*(S//10**22)+dy+up
   if j+1<k:require(x>0)
  require(x<=0)
 require((k==n+2)==(eta=='0' and n<100))
 require((k==n)==(n>29000 and eta in ('None','1/4')))
require(len(z)==len(set((v['n'],v['eta'])for v in z))==128)
print('First arrivals 1e-59, both directions confirmed:',collections.Counter(r['delta'] for r in z))
for i in range(1,5):
 t=[r for r in a if int(r['run'])==i]
 def tot(tag,S,key):return sum(int(x[key]) for x in S if x['method']==tag)
 for term in ('pairs','wall_ns','cpu_ns'):
  C,P=[tot(j,t,term)for j in ('convex','phase')]
  print(i,term,round(100*(C-P)/C,5),end='; ')
 print()
 for j in range(8):
  s=[r for r in t if int(r['batch'])<=j+1]
  require((tot('phase',s,'wall_ns')<tot('convex',s,'wall_ns'))==(j>=4))
 for z0 in ('convex','phase'):
  c=tot(z0,t,'wall_ns')
  require(c==sum(tot(z0,t,u)for u in ('prep_ns','start_ns','orbit_ns')))
# Exact upper bounds for the convex screening constants.
def defect(d,v,en):return F(v)/8+F(7,12)/(1-d)*((1+d)*en+2*d*v)
require(defect(F(1,2),1,F(5,3))==F(101,24))
require(defect(F(531,1000),F(1062,1000),F(3183,1000))<8)
require(F(101,24)+2+F(7,20)+F(32,3)+1<19)
# Check signed-test decisions against the stored truth values.
D=rows(y/'measured/convex.csv')
require(len(D)==128 and sum(x['new']!='?'for x in D)==65 and all(x['new'] in ('?',x['truth']) for x in D))
print('128 decisions, 65 certified, 63 deferred. Defect bounds passed.')
print('PASS')
