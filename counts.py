import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cert import *
getcontext().prec=58
a0,b0,k0=D('.88'),D('1.12'),D('.02')
def env(c,t,box):
 # Only for proposing trial endpoints.
 if not box:m=D(1);s=0
 elif t<=0:m=b0+t;s=1
 else:
  l=a0+t;u=b0-t;g=2*k0*c
  if t*(c-t/u)**2<=g:m=u;s=-1
  elif t*(c-t/l)**2>=g:m=l;s=1
  else:
   w=(g/t).sqrt()
   return c/2+k0/t-w,(w/2-k0/t)/t
 h=c*m-t
 return t/(2*m)-k0/h,(m-s*t)/(2*m*m)+k0*(c*s-1)/(h*h)
# Integer expression for L=base - sqrt(rad), at t=j/N, c=p/q
def rad(C,j,N,box):
 p,q=C
 if not box:M=N
 else:
  M=N*28//25-abs(j);l=N*22//25+abs(j)
  if j>0 and 25*j*(p*M-q*j)**2>p*q*N*M*M:
   if 25*j*(p*l-q*j)**2>=p*q*N*l*l:M=l
   else:return (25*j*p+q*N,50*j*q,p*N,25*q*j)
 x=p*M-q*j
 return 25*j*x-M*q*N,50*M*x,0,1
def sgn(x,y):
 a,b,p,q=x;c,d,h,k=y
 t=a*d+c*b
 if t<0:return -1
 w=(b*d)**2
 y=t*t*q*k-(p*k+h*q)*w
 if y<0:return -1
 f=y*y-4*p*h*q*k*w*w
 return (f>0)-(f<0)
def parts(x):return x.numerator,x.denominator
def count(c,d,noise,box,places,cap=200000):
 N=10**places;R=N*3//25;C,E=parts(c),parts(d)
 h=4*noise*N/(c+d);step=h.numerator//h.denominator
 c0,d1=dec(c),dec(d)
 stop=rad(C,R,N,box)
 def prop(z,w):
  x=-env(d1,-D(z)/N,box)[0]
  t=2*x+D('.044')
  for _ in range(11):
   a,b=env(c0,t,box);q=(a-x)/b
   t-=q
   if abs(q)<D('1e-46'):break
  a=min(R-1,max(-R,int(t*N//1)))
  def gate(j):return sgn(rad(C,j,N,box),w)
  if gate(a)>0:a-=1
  if gate(a+1)<=0:a+=1
  assert -R<=a<R and gate(a)<=0<gate(a+1)
  return a
 j=k=-R
 for i in range(1,cap+1):
  x=rad(E,-j,N,box);y=rad(E,-k,N,box)
  if sgn(stop,y)<=0:
   assert sgn(stop,x)<=0
   return i
  if i==cap:return cap+1
  q=prop(j,x);w=prop(k,y) if k!=j else q
  l,u=q-step-1,w-step+1
  assert -R<=l<=u<R
  j,k=l,u
def both(i,box,v,cap=200000):
 c,d=pair(i);a=count(c,d,v,box,28,cap);b=count(d,c,v,box,36,cap)
 assert a==b,(i,box,v,a,b)
 return a
if __name__=='__main__':
 cs=json.loads((W/'contacts.json').read_bytes())
 with open(W/'passage.csv','w',newline='') as file:
  wt=csv.writer(file);wt.writerow('pair model input nu K scaled'.split())
  for i in [1,2]:
   for box in [1,0]:
    nu=F(cs[f'{i}{box}']['nu'])
    for label in ['0','0.0165','0.0300','0.0350','0.0380','0.0400']+[f'k{j}' for j in range(3,8)]:
     v=down(nu,16)-F(1,10**int(label[1:])) if label[0]=='k' else F(label)
     if v>nu:
      assert v>nu+F(1,10**18);num='inf';b='-'
     else:
      num=both(i,box,v)
      assert num<=200000
      b=round(math.sqrt(float(nu-v))*num,8)
     if label=='0.0165':assert num==4+box
     print(i,box,label,num,b,flush=True);wt.writerow([i,box,label,fmt(v,16),num,b]);file.flush()
