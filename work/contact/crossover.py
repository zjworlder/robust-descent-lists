"""Simultaneous small gap and small curvature. Exact list bounds and rigorous
check of the uniform absolute inequality, including the displayed integral."""
from pathlib import Path
from math import isqrt
from fractions import Fraction as Q
import csv,io,sys
H=Path(__file__).resolve().parent
def need(ok):
    if not ok:raise ValueError('nonconclusive')
def atan(x):
    s=sum(Q((-1)**j,(2*j+1)*x**(2*j+1)) for j in range(24))
    return s,s+Q(1,49*x**49)
p,q=atan(5);r,s=atan(239)
pi_=(16*p-4*s,16*q-4*r)
def rad(z):
    e=10**28;y=isqrt(z.numerator*e*e//z.denominator)
    return Q(y,e),Q(y+1,e)
def estimate(e,a):
    l,h=rad(e/2);b=rad(e*(2*l+a))[0];c=rad(e*(2*h+a))[1]
    return pi_[0]/c,pi_[1]/b
def solve(k,a):
    S=10**30;T=S**3*2*a.denominator
    A=a.denominator;B=a.numerator*2*S*S
    e=10**(30-k);x=y=-S//2;n=1
    while x<S//2:
        nx=x+e+(A*x**4+B*x*x)//T
        ny=y+e+(A*y**4+B*y*y)//T+1
        n+=1
        need(nx<=ny and (nx>=S//2 or ny<S//2))
        x,y=nx,ny
    # Independent nearest-grid trajectory. Exact lower and upper rounding via a
    # common rational denominator, alternating powers are avoided here.
    M=10**37;D=M//10**k;u=v=-M//2
    for i in range(n-1):
        need(v<M//2)
        w,z=u*u,v*v
        u+=D+w*w//(2*M**3)+a.numerator*w//(a.denominator*M)
        v+=D+z*z//(2*M**3)+a.numerator*z//(a.denominator*M)+2
    need(u>=M//2)
    return n
def main():
    h=io.StringIO();w=csv.writer(h,lineterminator='\n')
    w.writerow(['k','eta','lambda_display','directions','integral_display','difference_display'])
    err=0
    for k in (2,3,4,5,6):
        e=Q(1,10**k)
        for a in map(Q,['0','.0001','.001','.01','.1','.25']):
            n=solve(k,a)
            l,r=estimate(e,a)
            need(r-l<Q(1,10**11) and r-19<n<l+19)
            err=max(err,abs(n-l),abs(n-r))
            w.writerow([k,str(a),f'{float(a)/(float(e)/2)**.5:.7f}',n,f'{float(l):.9f}',f'{float(n-l):.9f}'])
    t=H/'crossover.csv'
    if '--write' in sys.argv and not (H/'SHA256SUMS.txt').exists():t.write_bytes(h.getvalue().encode())
    need(t.read_bytes()==h.getvalue().encode())
    print('30 simultaneous estimates, max abs error below',float(err)+1e-7)
if __name__=='__main__':main()
