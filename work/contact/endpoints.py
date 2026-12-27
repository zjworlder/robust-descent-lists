"""Independent certificates for fixed-size transitions. Python 3.11+, standard library.
No numerical quadrature or transcendental floating-point functions in the bounds.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt
import io,csv,sys
H=Path(__file__).resolve().parent
def require(x,why='bound'):
    if not x:raise ArithmeticError(why)
def save(name,t):
    f=io.StringIO();csv.writer(f,lineterminator='\n').writerows(t)
    p=H/name
    if '--write' in sys.argv and not (H/'SHA256SUMS.txt').exists():p.write_bytes(f.getvalue().encode())
    require(p.read_bytes()==f.getvalue().encode(),name)
def grid(x):return x.numerator//x.denominator
def fmt(x,up=0,k=8):
    S=10**k
    v=-grid(-x*S) if up else grid(x*S)
    return ('-' if v<0 else '')+str(abs(v)//S)+'.'+str(abs(v)%S).zfill(k)
def pair(a,b,k=8):
    require(a<=b)
    return [fmt(a,0,k),fmt(b,1,k)]
Z=10**45
def root(x,p=2):
    v=grid(x*Z**p)
    if p==2:a=isqrt(v)
    else:
        a=0;b=1<<((v.bit_length()+p-1)//p)
        while b-a>1:
            c=(a+b)//2
            if c**p<=v:a=c
            else:b=c
    require(a**p<=v<(a+1)**p)
    return Q(a,Z),Q(a+1,Z)
def atan(x):
    # 64 terms after outward rounding. Return simplified enclosing grid values.
    require(0<=x<=Q(1,2))
    l=grid(x*Z);u=l+1
    def partial(k,m):return sum(Q((-1)**j*k**(2*j+1),(2*j+1)*Z**(2*j+1)) for j in range(m))
    return Q(grid(Z*partial(l,64)),Z),Q(1+grid(Z*partial(u,65)),Z)
a,b=atan(Q(1,5));c,d=atan(Q(1,239));pi0,pi1=16*a-4*d,16*b-4*c
def at(x):
    if x>1:
        a,b=at(1/x)
        return pi0/2-b,pi1/2-a
    if x>Q(1,2):
        a,b=atan((1-x)/(1+x))
        return pi0/4-b,pi1/4-a
    return atan(x)
def log(x):
    u=(x-1)/(x+1);require(abs(u)<Q(1,2))
    s=Q(grid(Z*u),Z);v=s+Q(1,Z)
    def h(t):return sum(2*t**k/k for k in range(1,120,2))
    E=Q(4,121*2**121)
    return Q(grid(Z*(h(s)-E)),Z),Q(1+grid(Z*(h(v)+E)),Z)
S=10**44
def inc(t,eta):
    if eta is None:return isqrt(abs(t)**3//(4*S))
    return (t*t*(eta.denominator*t*t+2*eta.numerator*S*S))//(2*eta.denominator*S**3)
def itail(x,eta):
    if eta is None:
        a,b=root(x);return 4/b,4/a
    if not eta:
        a=2/(3*x**3);return a,a
    l,h=root(2*eta)
    return (1/x-at(h/x)[1]/l)/eta,(1/x-at(l/x)[0]/h)/eta
def residual_tail(x,eta):
    if eta is None:
        w=root(x)[1];q=3*w/4;J=3*q
    else:q=2*x**3+2*eta*x;J=8*x**3/3+4*eta*x
    require(q<1)
    return q/8+Q(7,12)*((1+q)*J+2*q*q)/(1-q)
def phase(eta,m):
    # Negative orbit in distances, positive inverse orbit by monotone integer search.
    A=B=C=D=S//2
    for i in range(m):
        A,B=A-inc(A,eta)-1,B-inc(B,eta)
        # Lower/upper inverses are 1-Lipschitz, so only one search is needed.
        a,b=0,C
        while b-a>1:
            y=(a+b)//2
            if y+inc(y,eta)<C:a=y
            else:b=y
        require(a+inc(a,eta)<C<=b+inc(b,eta))
        C,D=a,b+(D-C)
    require(0<A<=B<S//2 and 0<C<=D<S//2)
    I=itail(Q(A,S),eta)[1]+itail(Q(C,S),eta)[1]
    J=itail(Q(B,S),eta)[0]+itail(Q(D,S),eta)[0]
    ll=log(Q(inc(A,eta),inc(D,eta)+1))[0]
    hh=log(Q(inc(B,eta)+1,inc(C,eta)))[1]
    t=residual_tail(Q(B,S),eta)+residual_tail(Q(D,S),eta)
    return 2*m-I-hh/2-t,2*m-J-ll/2+t
def integral(e,eta):
    if eta is None:
        l,h=root(4/e,3);u,v=root(Q(3))
        return 8*pi0*l/(3*v),8*pi1*h/(3*u)
    a,b=root(2*e)
    return pi0/root(e*(eta+b))[1],pi1/root(e*(eta+a))[0]
def hit(n,eta):
    T=10**22
    def test(k,upper):
        x=-S//2;e=k*(S//T)
        for j in range(n):
            x+=inc(x,eta)+e+upper
            if x>=S//2:return True
        return False
    a=0;b=T
    while b-a>1:
        q=(a+b)//2
        if test(q,0):b=q
        else:
            require(not test(q,1),'precision')
            a=q
    require(a>0 and not test(a,1) and test(b,0))
    return Q(a,T),Q(b,T)
def main():
    out=[['model','n','eta','e_lower','e_upper','phase_lo','phase_hi','n_minus_I_lo','n_minus_I_hi','residual_lo','residual_hi']]
    cache={}
    for tag in ['p1.5','pure4','positive','moving']:
        for n in [64,512,4096,32768]:
            eta={'p1.5':None,'pure4':Q(0),'positive':Q(1,4),'moving':Q(1,{64:16,512:64,4096:256,32768:1024}[n])}[tag]
            if eta not in cache:cache[eta]=phase(eta,8192)
            l,h=cache[eta]
            require(l<h<0 and h-l<Q(1,200))
            e0,e1=hit(n,eta)
            r=n-integral(e0,eta)[1];s=n-integral(e1,eta)[0]
            require(r<=s<0 and s-r<Q(1,100000))
            require(max(abs(r-h),abs(s-l))<-s,'correction')
            out.append([tag,n,str(eta),*pair(e0,e1,22),*pair(l,h),*pair(r,s),*pair(r-h,s-l)])
            print(tag,n,*out[-1][5:])
    save('uniform.csv',out)
if __name__=='__main__':main()
