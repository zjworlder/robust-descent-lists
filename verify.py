import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from counts import *
from collections import Counter
cs=json.loads((W/'contacts.json').read_bytes())
M=10**25
# Direct sign test of (2mx-t)(cm-t)+2m delta on the allowed m interval.
def poly(C,t,x,box):
 p,q=C
 l,u=(M*22//25+abs(t),M*28//25-abs(t)) if box else (M,M)
 assert l<=u
 a=50*x*p;b=q*M*M-25*t*(2*x*q+p*M);c=25*t*t*q*M
 def f(z):return (a*z+b)*z+c
 if a>0 and 2*a*l<-b<2*a*u:return 4*a*c-b*b
 return min(f(l),f(u))
def bridge(c,d,z,t,box,sg):
 y=env(c[1],D(t)/M,box)[0];x=-env(d[1],-D(z)/M,box)[0]
 X=int((x+y)*M/2)
 # strict positivity proves a common shift. Strict negativity of both minima proves disjointness.
 assert poly(c[0],t,X,box)*sg>0 and poly(d[0],-z,-X,box)*sg>0,(t,z,X,sg)
def inp(c):return parts(c),dec(c)
def check(i,box,nu,K):
 c,d=pair(i);v=4*nu*M/(c+d);floor=v.numerator//v.denominator
 c,d=map(inp,(c,d));R=3*M//25
 for sg in (1,-1):
  z=-R
  for j in range(1,K+1):
   if j==K:
    if sg==1:bridge(c,d,z,R,box,sg)
    break
   if j==K-1 and sg==-1:
    bridge(c,d,z,R,box,-1)
    break
   x=-env(d[1],-D(z)/M,box)[0];t=x*2+D('.045')
   for _ in range(14):
    f,df=env(c[1],t,box);step=(x-f)/df
    t+=step
    if abs(step)<D('1e-42'):break
   T=int(t*M)-sg*32
   bridge(c,d,z,T,box,sg)
   a=T-floor-(sg==1)
   assert z<a<R
   z=a
def contact_check(i):
 c,d=pair(i);k=(c+d)/2
 C,D1=inp(c),inp(d)
 H=F('.081') if i==1 else F('.0815')
 for j in range(-1200,0):
  bridge(C,D1,j*(M//10000),(j+1)*(M//10000)+int(M*H),1,1)
 obj=cs[f'{i}1']
 e=F(1,10**18)
 lo=F(obj['nu']);hi=lo+e
 l=F(obj['z'])-10*e;u=l+21*e
 # For h=2nu/k, the derivative vanishes in this interval even at the two trial radii.
 for x in [lo,hi]:
  h=2*x/k
  a,b,s,r0,*_=values(c,d,l+h,l)
  p,q,t,v,*_=values(c,d,u+h,u)
  assert s>r0 and t<v
  if x==lo:assert a-b+(u-l)*(s-r0)<0
  else:assert a-b>0
 print('cell and tangent checks',i,fmt(l,18),fmt(u,18))
 t0=F(cs[f'{i}0']['nu'])
 def fixed(v):return v*v-k*k*v+2*d0*k*k
 assert fixed(t0)>0>fixed(t0+e)
def rows(f):return list(csv.DictReader((W/f).read_text().splitlines()))
if __name__=='__main__':
 for i in (1,2):contact_check(i)
 for x in rows('limits.csv'):
  i,b,k=[int(x[j]) for j in ('pair','model','K')]
  assert F(x['hi'])-F(x['lo'])==F('1e-13')
  for j,key in enumerate(['lo','hi']):check(i,b,F(x[key]),k+j)
 print('80 endpoint checks passed',flush=True)
 for x in rows('passage.csv'):
  i,b=int(x['pair']),int(x['model']);v=F(x['nu'])
  u=F(cs[f'{i}{b}']['nu'])
  if x['K']=='inf':
   assert v>u+F('1e-18');continue
  k=int(x['K']);assert v<u
  check(i,b,v,k)
  if x['input'][0]=='k':
   assert v==down(u,16)-F(1,10**int(x['input'][1:]))
   assert abs(float(x['scaled'])-math.sqrt(float(u-v))*k)<1.e-8
  print(i,b,x['input'],k,flush=True)
 print('PASS')
