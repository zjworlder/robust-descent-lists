"""Independent integer bracketing of the monotone recurrence, balanced transfer only.
No floating arithmetic in any decision. Uses both roundings, two state grids and
opposite traversal directions. Samples test the proof, they do not establish a limit.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt,sqrt,pi
import sys,json,csv,io
home=Path(__file__).resolve().parent
r=F(3,25); delta=F(1,50)
def check(z):
    if not z:raise ArithmeticError('bracket')
def sq(a,N):
    w=isqrt(a.numerator*N*N//a.denominator)
    check(w*w*a.denominator<=a.numerator*N*N<(w+1)**2*a.denominator)
    return F(w,N),F(w+1,N)
def count(c,d,noise,places):
    # State j/N is the lower compatible t for the current best action.
    # ceil and floor propagate bounds on the largest reachable state.
    N=10**places
    K=(c+d)/2
    shift=2*N*noise/K
    step=shift.numerator//shift.denominator
    finish=r/2-delta/(c-r)
    def value(j):return F(j,2*N)+delta/(d+F(j,N))
    def root_floor(x):
        # floor N*u_c(x) via strict upper bound on the radical scaled by a
        # common denominator. Substitution checks both adjacent grid points.
        S=c-2*x;G=c+2*x
        den=S.denominator*G.denominator*25
        # Using a common denominator, G*N*den is integral.
        A=G.numerator*(den//G.denominator)*N
        B=(S.numerator*(den//S.denominator)*N)**2-4*(N*den)**2//25
        w=isqrt(B)
        j=(A-w-int(w*w!=B))//(2*den)
        def behind(i):
            return (i*x.denominator-2*N*x.numerator)*(c.numerator*N-c.denominator*i)*25<=x.denominator*c.denominator*N*N
        check(behind(j) and not behind(j+1))
        return j
    j=k=-int(N*r);num=1
    while True:
        lx,hx=value(j),value(k)
        if hx>=finish:
            check(lx>=finish)
            return num
        a,b=root_floor(lx)-step-1,root_floor(hx)-step+1
        check(j<a<=b and k<b and b<N*r)
        j,k,num=a,b,num+1
def demo():
    dat=json.loads((home/'wing_certificates.json').read_bytes())
    stream=io.StringIO();w=csv.writer(stream,lineterminator='\n')
    w.writerow(['pair','nu','nu_star_lo','nu_star_hi','direction_count','scaled_count','limit_approx'])
    for name,bag in dat.items():
        c,d=[1-2*F(bag[key]) for key in ['p','q']]
        K=(c+d)/2
        a,b=-r/2+delta/(d-r),r/2-delta/(c-r)
        x0=(c-d)/4
        check(a<x0<b and min(c-2*b,d+2*a)**2>8*delta)
        low,high=sq(K*K-8*delta,10**32)
        left=K*(K-high)/2;right=K*(K-low)/2
        scale=10**16
        j=int(left*scale)
        check(int(right*scale)==j)
        S=sqrt(float(K*K-8*delta))
        theory=pi*(1+float(K)/S)*sqrt(float(K)*S**3/(32*float(delta)))
        labels=[F('.0165'),F('.04')]+[F(j,scale)-F(1,10**dgt) for dgt in range(3,7)]
        counts=[]
        for noise in labels:
            check(0<noise<left<right)
            num=count(c,d,noise,24)
            check(num==count(d,c,noise,28))
            counts.append(num)
            w.writerow([name,str(noise),f'0.{j:016d}',f'0.{j+1:016d}',num,f'{num*sqrt(float(left-noise)):.9f}',f'{theory:.9f}'])
        check(counts[0]==bag['cases'][-1]['size']==4 and counts==sorted(counts))
        print(name,counts)
    return stream.getvalue().encode()
if __name__=='__main__':
    p=home/'critical.csv'
    out=demo()
    if '--write' in sys.argv and not (home/'SHA256SUMS.txt').exists():p.write_bytes(out)
    check(out==p.read_bytes())
