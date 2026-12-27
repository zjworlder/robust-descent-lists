"""Post-review fractional crossover. Exact interval arithmetic; no sampled quadrature error estimates."""
import math,csv,sys
from pathlib import Path
from fractions import Fraction as Q
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'contact'))
import endpoints as a
from endpoints import root as sqrtbox,at,require,log,pair,S,grid
def step(i,eta):
    j=abs(i)
    # S*|x|^(3/2) (x_abs/2+eta)
    return math.isqrt(j**3*(j+2*(eta*S).numerator)**2//(4*S**3))
def tail(x,eta):
    l,r=sqrtbox(x);v,w=sqrtbox(2*eta)
    return (2/eta*(1/r-at(w/l)[1]/v),2/eta*(1/l-at(v/r)[0]/w))
def defect(x,eta):
    s=sqrtbox(x)[1]
    d=5*s**3/4+3*eta*s/2
    J=25*s**3/12+9*eta*s/2
    require(d<1)
    return d/8+Q(7,12)*((1+d)*J+2*d*d)/(1-d)
def simpson(w,N):
    # I/n=4 integral over [0,1] of two ratios. Bound divided derivatives by Leibniz.
    require(w>0 and N%2==0)
    W=w.numerator;D=w.denominator
    total=0;E=10**32
    for j in range(N+1):
        b=2*D*j*N**4*E//(2*W*N**5+D*(2*j**3*N**2+j**5))
        c=2*D*j*j*N**3*E//(2*W*j**5+D*(2*j*j*N**3+N**5))
        total+=(1 if j in (0,N) else 4 if j%2 else 2)*(b+c)
    def derivative(deg,pol):
        d=[sum(v*math.comb(k,i) for k,v in pol.items())for i in range(5)]
        M=[]
        for i in range(5):
            M.append((math.comb(deg,i)+sum(d[j]*M[i-j]for j in range(1,i+1)))/pol[0])
        return 24*M[4]
    b=4*(derivative(1,{0:w,3:Q(1),5:Q(1,2)})+derivative(2,{0:Q(1,2),2:Q(1),5:w}))/(180*N**4)
    ctr=Q(4*total,3*N*E)
    return ctr-b,ctr+b+Q(8,E)
def reverse(n,eta,e,high):
    # Distances from target; independently floored square root before multiplication
    R=10**62;k=(R*eta).numerator;d=(R*e).numerator;t=R
    require((R*eta).denominator==(R*e).denominator==1)
    for j in range(n):
        v=abs(t-R//2)
        r=math.isqrt(R*v)
        h=v*(v+2*k)*(r+high)//(2*R*R)+high
        t-=h+d
        if t<=0:return True
    return False
def run(out):
    # Substitute this profile in the generic zero-slack endpoint and threshold routines.
    a.inc=step;a.itail=tail;a.residual_tail=defect
    result=[]
    for t in (4,8,16,32):
        eta=Q(1,t*t);n=t**3
        require((eta*S).denominator==1)
        l,h=a.hit(n,eta)
        require(not reverse(n,eta,l,1) and reverse(n,eta,h,0))
        u,v=a.phase(eta,4096)
        B=n*(1-simpson(l*t**5,32768)[1])
        C=n*(1-simpson(h*t**5,32768)[0])
        require(B<C<0 and u<v<0 and max(abs(B-v),abs(C-u))<-C)
        result.append([n,str(eta),*pair(l,h,22),*pair(u,v),*pair(B,C),*pair(B-v,C-u)])
        print(n,result[-1][4:],flush=True)
    with (out/'fractional.csv').open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow('n eta e_lo e_hi phi_lo phi_hi leading_lo leading_hi residual_lo residual_hi'.split());z.writerows(result)
if __name__=='__main__':run(Path(sys.argv[1]))
