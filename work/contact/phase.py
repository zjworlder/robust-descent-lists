"""Certified critical gaps and endpoint phase bounds for symmetric pure contacts.
Integer rounding and rational arithmetic only, except columns labelled display.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import pi,sin
import io,csv,sys
H=Path(__file__).resolve().parent
def demand(b,msg):
    if not b:raise ArithmeticError(msg)
def table(filename,values):
    out=io.StringIO()
    csv.writer(out,lineterminator='\n').writerows(values)
    p=H/filename
    if '--write' in sys.argv and not (H/'SHA256SUMS.txt').exists():p.write_bytes(out.getvalue().encode())
    demand(p.read_bytes()==out.getvalue().encode(),filename)
def cutoff(n,p):
    # Locate exact endpoint transition with a strict interval, not binary64.
    T=10**18;S=10**42;den=2*S**(p-1)
    def hits(d,sign):
        i=-S//2;e=d*(S//T)
        for _ in range(n):
            i+=e+(i**p)//den+sign
            if i>=S//2:return True
        return False
    a=0;b=T
    while b-a>1:
        m=(a+b)//2
        if hits(m,0):b=m
        elif not hits(m,1):a=m
        else:raise ArithmeticError('ambiguous transition')
    demand(not hits(a,1) and hits(b,0) and a>0,'threshold')
    return a,b,T
S=10**30
def loglo(y):
    # floor bounds for log(1+y/S). |y/S| <= 1/4 so |w|<=1/7.
    d=2*S+y
    v=y;u=d;L=0
    for k in range(1,22,2):
        L+=2*S*v//(k*u)
        u*=d*d;v*=y*y
    # Each truncation costs less than one tick, both tail signs possible.
    return L-2*S*49//(7**23*23*48)-1
def loghi(y):return loglo(y)+13+2*(2*S*49//(7**23*23*48)+1)
def residual_bounds(lo,hi,p):
    # Integral term decreases, logarithm term increases.
    def part(y):
        t=S+y
        n=sum(t**j*S**(p-2-j) for j in range(p-1))
        return (n*S*S)//((p-1)*t**(p-1))
    demand(-S//4<=lo<=hi<=S//4,'Taylor domain')
    return part(hi)+p*loglo(lo)//2-S,part(lo)+p*loghi(hi)//2-S+1
def inv(y,p):
    den=2*S**(p-1);i=y
    while True:
        step=(i*den+i**p-y*den)//(den+p*i**(p-1))
        if step<=0:break
        i-=step
    while i*den+i**p>y*den:i-=1
    demand(i*den+i**p<=y*den<(i+1)*den+(i+1)**p,'inverse')
    return i
def tail(p,x):
    q=Q(p,2)*Q(x,S)**(p-1)
    return q/8+Q(7,12)/(1-q)*((1+q)*p*q/(p-1)+2*q*q)
def phase(p,N):
    l=h=v=w=S//2;lo=hi=0
    den=2*S**(p-1);den2=2*S**(p-2)
    for _ in range(N):
        # Forward negative half, then backward positive half (step starts at preimage).
        a,b=residual_bounds((-h**(p-1))//den2,-(l**(p-1)//den2),p)
        l,h=l-l**p//den-1,h-h**p//den
        v,w=inv(v,p),inv(w,p)+1
        c,d=residual_bounds(v**(p-1)//den2,w**(p-1)//den2+1,p)
        demand(0<l<=h<S//2 and 0<v<=w<S//2 and a<=b and c<=d,'interval')
        lo+=a+c;hi+=b+d
    J=-Q(2**(p+1),p-1)
    B=tail(p,h)+tail(p,w)
    return J-Q(hi,S)-B,J-Q(lo,S)+B
def main():
    ii=[['p','terms_each_side','phi_lower','phi_upper']]
    jj=[['p','n_gaps','d_lower','d_upper','display_n_minus_leading','display_leading_only_relative_error','display_corrected_relative_error']]
    for p in [2,4,6]:
        L,U=phase(p,16384)
        # Emit outward rounded endpoints.
        l=int((L*10**8)//1);u=int(-((-U*10**8)//1))
        demand(0<u-l<110000,'phase width')
        ii.append([p,16384,f'-{(-l)//10**8}.{(-l)%10**8:08d}',f'-{(-u)//10**8}.{(-u)%10**8:08d}'])
        coef=2*pi*2**(1/p)/(p*sin(pi/p))
        for n in [32,128,512,2048,8192]:
            a,b,T=cutoff(n,p);d=(a+b)/(2*T)
            z=n-coef*d**(1/p-1)
            rel=lambda mu:(coef/(n-mu))**(p/(p-1))/d-1
            jj.append([p,n,f'0.{a:018d}',f'0.{b:018d}',f'{z:.9f}',f'{rel(0):.11g}',f'{rel(float((L+U)/2)):.11g}'])
        print(ii[-1],jj[-1][4:])
    table('phase.csv',ii);table('thresholds.csv',jj)
if __name__=='__main__':main()
