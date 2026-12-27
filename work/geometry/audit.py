"""Secondary check on geometry results. No imports from the generating code."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
from collections import Counter
import csv,json
base=Path(__file__).resolve().parent
results=json.loads((base/'wing_certificates.json').read_bytes())
critical=list(csv.DictReader((base/'critical.csv').read_text().splitlines()))
stats=Counter()
def need(c):
    if not c:raise ValueError('secondary audit')
def bern(f,l,h,k=0):
    # Coefficients of a quadratic in Bernstein form. No extrema calculation.
    a=f(l);b=f(h);m=(l+h)/2;c=f(m)
    if min(a,b,c)<0:return False
    if 4*c>=a+b:return True
    need(k<18)
    return bern(f,l,m,k+1) and bern(f,m,h,k+1)
D=F(1,50);nu=F(33,2000);rmax=F(3,25)
den=F('.92')*(1-rmax)-rmax
need(1/(2*(1+rmax))-D/den**2>F('.40') and rmax/(2*(1-rmax)**2)+D/den**2<F('.12'))
def cover(c,d,case,force=False):
    box=(case['model']=='box' or force)
    r=F(case['rho'],100);k=(c+d)/2
    y=-k*r-nu
    for cell in case['slabs']:
        a,b,x=map(F,[cell['a'],cell['b'],cell['x']])
        need(y==a<b and abs(x)<F('.5'));y=b
        for t,z,h in [(min(r,(b+nu)/k),c,x),(min(r,(nu-a)/k),d,-x)]:
            tail=r-abs(t) if box else 0
            need(tail>=0)
            def g(m):
                rate=z*m-t
                # excess over required gain, multiplied by 2m
                return 2*m*D-rate*t+2*m*rate*h
            if not bern(g,1-tail,1+tail):return False
            stats['slice_tests']+=1
    need(y==k*r+nu)
    return True
for key,entry in results.items():
    p,q=map(F,[entry['p'],entry['q']]);c,d=1-2*p,1-2*q
    k=1-p-q
    need(F('.92')<min(c,d)<max(c,d)<1)
    need([a['size'] for a in entry['cases']]==[1,1,2,3,5,4])
    for case in entry['cases']:
        r=F(case['rho'],100)
        need(cover(c,d,case))
        rows=[]
        for w in case['obstruction']:
            y=F(w['y'])
            ends=[]
            for j in ['left_mt','right_mt']:
                m,t=map(F,w[j])
                A,B=m-t,m+t
                need(1-r<=min(A,B)<=max(A,B)<=1+r and (case['model']=='box' or A+B==2))
                a,b=(1-p)*A,p*B
                f,g=q*A,(1-q)*B
                need(a>b and g>f and abs((f+g-a-b)/2-y)<=nu)
                target=A*B/(A+B)-D
                need(target>F('.05'))
                ends.append(((target-b)/(a-b),(g-target)/(g-f)))
            rows.append((max(t[0] for t in ends),min(t[1] for t in ends)))
        for a,b in combinations(rows,2):
            need(a[1]<b[0])
            stats['witness_pairs']+=1
        need(len(rows)==len(case['slabs'])==case['size'])
        stats['certificates']+=1
    need(not cover(c,d,entry['cases'][-1],True))
    stats['negative_controls']+=1
    # Every tabulated threshold lies strictly between the two decimal bounds.
    # The small root solves n^2-k^2 n+2D k^2=0.
    for rec in [u for u in critical if u['pair']==key]:
        a,b=[F(rec[s]) for s in ['nu_star_lo','nu_star_hi']]
        P=lambda n:n*n-k*k*n+2*D*k*k
        need(0<F(rec['nu'])<a<b<k*k/2 and P(a)>0>P(b) and b-a==F(1,10**16))
        stats['critical_bounds']+=1
    # Left and right endpoints of the balanced traversal lie on opposite sides.
    need(-rmax/2+D/(d-rmax)<(c-d)/4<rmax/2-D/(c-rmax))
    # Cross-check one-action threshold without divisions.
    a,b=map(F,entry['threshold']['rho1'])
    P=lambda z:z*(c-z)*(d-z)-D*(c+d-2*z)
    need(P(a)<0<P(b) and b-a<F('1e-16'))
need(stats['certificates']==stats['critical_bounds']==24 and stats['negative_controls']==4)
print(json.dumps(stats,sort_keys=True))
