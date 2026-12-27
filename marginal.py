import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import *
# Floating search proposes trial endpoints only.
def fast(c,t,b):
 if not b:m=1;s=0
 elif t<=0:m=1.12+t;s=1
 else:
  l=.88+t;u=1.12-t
  if t*(c-t/u)**2<=.04*c:m=u;s=-1
  elif t*(c-t/l)**2>=.04*c:m=l;s=1
  else:
   w=(.04*c/t)**.5
   return c/2+.02/t-w,(w/2-.02/t)/t
 h=c*m-t
 return t/(2*m)-.02/h,(m-s*t)/(2*m*m)+.02*(c*s-1)/(h*h)
def proposal(i,b,k):
 c,d=map(float,pair(i))
 top=fast(c,.12,b)[0]
 def ok(v):
  h=4*v/(c+d);z=-.12
  for j in range(k):
   x=-fast(d,-z,b)[0]
   if x>=top:return True
   t=2*x+.044
   for _ in range(10):
    u,p=fast(c,t,b)
    t-=(u-x)/p
    if abs(u-x)<1e-16:break
   z=t-h
  return False
 hi=float(cs[f'{i}{b}']['nu']);lo=0.
 for _ in range(51):
  mid=(lo+hi)/2
  if ok(mid):lo=mid
  else:hi=mid
 l=F(round(mid*10**15)-1,10**15)
 h=l+F(2,10**15)
 for nu,L in [(l,k),(h,k+1)]:
  assert both(i,b,nu)==L
  check(i,b,nu,L)
 return l,h
with open(W/'marginal.csv','w',newline='')as f:
 w=csv.writer(f);w.writerow('pair model n a b c d ratio_lo ratio_hi'.split())
 for i in (1,2):
  for box in (0,1):
   c,d=pair(i);key=f'{i}{box}'
   osc=(F('.15'),F('.152')) if not box else (F('.157'),F('.158'))
   assert test(c,d,-r,r-osc[1],box)<0<test(c,d,-r,r-osc[0],box)
   for n in (128,1024,4096):
    a,b=proposal(i,box,n+1)
    v,u=proposal(i,box,n+2)
    L=F(cs[key]['coef']);H=L+F(1,10**12)
    low=n**3*(v-b)/(2*H*H); high=n**3*(u-a)/(2*L*L)
    assert 0<low<high
    l=down(low,5);h=down(high,5)+F('1e-5')
    line=[i,box,n,*[fmt(z,15)for z in (a,b,v,u)],fmt(l,5),fmt(h,5)]
    w.writerow(line);f.flush()
    print(*line,flush=True)
print('PASS')
