"""Fixed-budget inversions. Exact rational arithmetic for comparisons and outward brackets."""
from pathlib import Path
import sys,csv
from fractions import Fraction as F
from math import isqrt
from collections import Counter
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'contact'))
import endpoints as a
def check(ok):
    if not ok:raise ArithmeticError('bound')
def dec(x,upper=0):return a.fmt(x,upper,20)
def inv(n,eta,h0,h1):
    # I(e)=n-Phi. Enclose both roots, expanding bounds on Phi.
    def solve(h):
        S=10**34;l=0;r=S
        while r-l>1:
            m=(r+l)//2
            v,w=a.integral(F(m,S),eta)
            if v+h>n:l=m
            elif w+h<n:r=m
            else:
                check(a.integral(F(m-1,S),eta)[0]+h>n and a.integral(F(m+1,S),eta)[1]+h<n)
                l=m-1;r=m+1;break
        check(l>0 and a.integral(F(l,S),eta)[0]+h>n and a.integral(F(r,S),eta)[1]+h<n)
        return F(l,S),F(r,S)
    return solve(h0)[0],solve(h1)[1]
def orbit(e,n,eta,ceil):
    s=10**49;t=-s//2
    k=e*s;check(k.denominator==1)
    for i in range(n):
        if eta is None:g=isqrt(abs(t)**3//(4*s))
        else:g=t*t*(eta.denominator*t*t+2*eta.numerator*s*s)//(2*eta.denominator*s**3)
        t+=k.numerator+g+ceil
        if t>=s//2:return True
    return False
def decide(lo,hi,e):
    return 'Y' if e>=hi else 'N' if e<lo else '?'
def generate(out):
    A=[];B=[]
    for row in csv.DictReader((root/'contact/uniform.csv').read_text().splitlines()):
        tag=row['model'];n=int(row['n']);eta=None if row['eta']=='None' else F(row['eta'])
        l,h,L,H=[F(row[x]) for x in ('e_lower','e_upper','phase_lo','phase_hi')]
        r,s=inv(n,eta,0,0);u,v=inv(n,eta,L,H)
        err=max(abs(u/h-1),abs(v/l-1))
        check(r>h and err<r/h-1)
        A.append([tag,n,dec(r),dec(s,1),dec(u),dec(v,1),dec(r/h-1),dec(s/l-1,1),dec(err,1)])
        d=F(8) if eta is None else F(101,24)
        g=F(1,6) if eta is None else F(1,32)+eta/4
        t0,t1=a.itail(F(1,2),eta)
        lo=n-d+2*t0/(1+1/(n*g));hi=n+d+2*t1
        for j in (1,10,100,500):
            for sign in (-1,1):
                e=(l+h)/2*(1+F(sign*j,10000))
                truth='Y' if sign==1 else 'N'
                check(0<e<8 and (e>h if sign>0 else e<l))
                check(orbit(e,n,eta,sign<0)==(sign>0))
                # Enclose I(e_n) by a defect inequality. I is strictly decreasing.
                i,k=a.integral(e,eta)
                guard='Y' if k<=lo else 'N' if i>hi else '?'
                check(guard=='?' or guard==truth)
                p=decide(r,s,e);q=decide(u,v,e)
                check(p==('Y' if k<=n else 'N' if i>n else '?'))
                check(q==('Y' if k+H<=n else 'N' if i+L>n else '?'))
                B.append([tag,n,sign*j,str(e),truth,p,q,guard])
    out.mkdir(exist_ok=True,parents=True)
    for file,data,schema in [('errors',A,'model n integral_lo integral_hi corrected_lo corrected_hi relative_floor relative_ceiling corrected_abs_ceiling'),('decisions',B,'model n signed_bp slack truth integral corrected guard')]:
        with (out/(file+'.csv')).open('w',newline='') as f:
            c=csv.writer(f);c.writerow(schema.split());c.writerows(data)
    for j in (5,6,7):
        print(j,Counter((t[4],t[j])for t in B))
    print([(r[0],r[1],float(r[-3]),float(r[-1])) for r in A])
if __name__=='__main__':generate(Path(sys.argv[1]))
