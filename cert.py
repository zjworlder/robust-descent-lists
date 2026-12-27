from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D,getcontext
import math,json,csv,hashlib
getcontext().prec=66
W=Path(__file__).resolve().parent
G=W/'work/geometry'
data=json.loads((G/'wing_certificates.json').read_bytes())
def dec(x):return D(x.numerator)/D(x.denominator)
def fmt(x,n=18):return format(dec(x),f'.{n}f')
def down(x,n):return F(int(x*10**n),10**n)
def pair(i):
 z=data[str(i)+'_station'];return [1-2*F(z[k])for k in ['p','q']]
A=F(22,25);B=F(28,25);r=F(3,25);d0=F(1,50)
# Return (base, radicand), L=base-sqrt(radicand)
def raw(c,t,box):
 assert -r<=t<=r
 if box:
  l=A+abs(t);u=B-abs(t)
  if t<=0 or t*(c-t/u)**2<=2*d0*c:m=u
  elif t*(c-t/l)**2>=2*d0*c:m=l
  else:return (c/2+d0/t,2*d0*c/t)
 else:m=F(1)
 return t/(2*m)-d0/(c*m-t),F(0)
def sign(p,q):
 a,h=p;b,k=q;x=a+b
 if x<0:return -1
 y=x*x-h-k
 if y<0:return -1
 z=y*y-4*h*k
 return (z>0)-(z<0)
def test(c,d,z,t,box=True):return sign(raw(c,t,box),raw(d,-z,box))
def values(c,d,t,z):
 X=c*A-(1-c)*t;Y=d*B+(1-d)*z
 p=t/(2*(A+t))-d0/X
 q=z/(2*(B-z))+d0/Y
 u=A/(2*(A+t)**2)-d0*(1-c)/X**2
 v=B/(2*(B-z)**2)-d0*(1-d)/Y**2
 pp=A/(A+t)**3+2*d0*(1-c)**2/X**3
 qq=B/(B-z)**3+2*d0*(1-d)**2/Y**3
 return p,q,u,v,pp,qq
def locate(c,d):
 # Newton on the two active branches only proposes rational cuts.
 t=D('.098');z=D('.017')
 for _ in range(8):
  p,q,u,v,pp,qq=map(dec,values(c,d,F(t),F(z)))
  f=p-q;k=u-v;det=u*qq+v*pp
  t-=(f*qq-v*k)/det;z+=(f*pp+u*k)/det
 return F(t),F(z)
def root(x):
 n=10**42;j=math.isqrt(x.numerator*n*n//x.denominator)
 return F(j,n),F(j+1,n)
def atan(k):
 a=sum(F((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(32))
 return a,a+F(1,65*k**65)
p1,p2=atan(5);q1,q2=atan(239)
piL,piH=16*p1-4*q2,16*p2-4*q1
def contact(i,box):
 c,d=pair(i);K=(c+d)/2
 assert F('.97')<c<F('.98') and F('.93')<d<F('.94')
 a=-raw(d,r,box)[0];b=raw(c,r,box)[0]
 if not box:
  sl,sh=root(K*K-8*d0);x=(c-d)/4
  assert a<x<b and min(c-2*b,d+2*a)**2>8*d0
  hl,hh=K-sh,K-sl
  zl,zh=(c-d-hh)/2,(c-d-hl)/2
  bl=16*d0/(sh**3*(1+K/sl)**2);bh=16*d0/(sl**3*(1+K/sh)**2)
 else:
  H=[F('.081'),F('.0815')][i-1]
  assert test(c,d,F(0),F('.07'))<0 and test(c,d,F(0),r)>0
  for j in range(1200):
   z=F(j-1200,10000)
   assert test(c,d,z,z+F(1,10000)+H)<0
  t,z=locate(c,d)
  hl=down(t-z,30);hh=hl+F(1,10**30)
  zl=down(z,24);zh=zl+F(1,10**24)
  assert 0<zl<zh and F('.07')<hl<hh<H and zh+hh<r
  # Uniform strict tangent upper bound at h_lo over z in [0,r-h_lo]
  p,q,u,v,_,_=values(c,d,z+hl,z)
  assert p-q+r*abs(u-v)<0
  p,q,u,v,_,_=values(c,d,zl+hh,zl)
  assert p-q>0 and u>v
  p,q,u,v,_,_=values(c,d,zh+hl,zh)
  assert u<v
  tl,th=zl+hl,zh+hh
  # -P''=A/(A+t)^3+... increasing second term, R'' likewise mixed
  bl=(A/(A+th)**3+2*d0*(1-c)**2/(c*A-(1-c)*tl)**3+B/(B-zl)**3+2*d0*(1-d)**2/(d*B+(1-d)*zh)**3)/(2*values(c,d,tl,zl)[2])
  bh=(A/(A+tl)**3+2*d0*(1-c)**2/(c*A-(1-c)*th)**3+B/(B-zh)**3+2*d0*(1-d)**2/(d*B+(1-d)*zl)**3)/(2*values(c,d,th,zh)[2])
  assert test(c,d,zh,r)>0
 assert 0<bl<=bh
 nl,nh=K*hl/2,K*hh/2;cl=piL*root(K/(2*bh))[0];ch=piH*root(K/(2*bl))[1]
 ans={}
 for k,x,y,n in [('gap',hl,hh,18),('z',zl,zh,18),('nu',nl,nh,18),('coef',cl,ch,12),('beta',bl,bh,12)]:
  # floor, including negative z
  f=x*10**n;j=f.numerator//f.denominator
  assert F(j,10**n)<x<=y<F(j+1,10**n)
  ans[k]=fmt(F(j,10**n),n)
 print(i,box,ans,flush=True)
 return ans
if __name__=='__main__':
 out={str(i)+str(j):contact(i,j) for i in (1,2)for j in (0,1)}
 (W/'contacts.json').write_text(json.dumps(out,indent=2))
