"""Independent rational checks of segment support and the local bounds of Theorems S1 and S2.
Uses raw archived rows and segment labels, no menu tables, solvers or stored root calculations.
Python 3.12, standard library. No data generation or design evaluation.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import zipfile,json,csv
root=Path(__file__).resolve().parent
def need(ok,msg):
    if not ok:raise ValueError(str(msg))
def dot(v,w):return sum(a*b for a,b in zip(v,w,strict=True))
def diff(v,w):return tuple(a-b for a,b in zip(v,w,strict=True))
def vertices(c):
    # Use all signed-axis pairs. Intersections along diagonals merely add the origin.
    nodes=[tuple(Q(i==j)*sign for i in range(3)) for j in range(3) for sign in [-1,1]]
    out={v for v in nodes if dot(v,c)<=0}
    for a,b in product(nodes,repeat=2):
        s=dot(a,c);t=dot(b,c)
        if s<0<t:out.add(tuple((t*x-s*y)/(t-s) for x,y in zip(a,b)))
    return out
def endpoint_values(b,z,y):
    for err in product((-E,E),repeat=3):
        h=tuple(x+v for x,v in zip(b,err))
        yield h,dot(h,z)-dot(h,y)
E=Q(3,100);d=Q(1,50);tau=Q(1,20)
with zipfile.ZipFile(root/'previous.zip') as arch:
    def lines(n):return arch.read(n).decode('utf-8-sig').splitlines()
    raw=[json.loads(s,parse_float=Q) for s in lines('base/sealed_predictions.jsonl')]
    eligible={i for i,r in enumerate(csv.DictReader(lines('base/commitment.csv'))) if r['policy']=='adjust'}
    faces=json.loads(''.join(lines('支撑面/face_bounds.json')))['rows']
need(eligible=={f['i'] for f in faces} and len(faces)==len(eligible)==82,'selected indices')
radii={}; bounds={}; cross=0; card3=0
for f in faces:
    v=raw[f['i']];seed=v['seed']
    need(seed==f['seed'] and v['error']==E,seed)
    a,b=(tuple(-x for x in row) for row in v['estimate'])
    z,y=(tuple(map(Q,f[k])) for k in ('z1','z2'))
    D=vertices(v['A'])
    need(z in D and y in D and min(z+y)>=0 and sum(z)==sum(y)==1,seed)
    u=dot(a,diff(z,y));w=dot(b,diff(y,z));g=u+w
    th=dot(diff(b,a),y)/g;R=2*E/g
    q=tuple(th*s+(1-th)*t for s,t in zip(z,y))
    gm=dot(a,q)-tau-E;e=E*sum(map(abs,diff(z,y)))
    need(min(u,w)>e and gm>0 and min(th,1-th)>R and dot(b,q)==dot(a,q),seed)
    # For each vertex, bound the two ratios independently. Max of a
    # linear-fractional function with positive denominator occurs at a corner.
    first=list(endpoint_values(a,z,y));second=list(endpoint_values(b,y,z))
    for k in D:
        left=max(dot(m,diff(k,q))/U for m,U in first)
        right=min(dot(m,diff(q,k))/W for m,W in second)
        need(left<=right,(seed,k,'uniform projection'))
        cross+=1
    need(d*g*g<4*E*u*w,seed)
    def side(u,w,t,flag):
        r=R-d/u; h0=d*g/(u+e); c=(w+e)/g; om=(d-(w+e)*r)/c
        r0=1-r/(1-t);x=min(gm/w,r)
        need(r>0 and om>0 and w*(t+R)<=g*(t+r) and (g-2*e)*r0>w,seed)
        need(x<r or gm>w*r,seed)
        bounds[seed,flag]=(h0,h0+om,h0+(g-2*e)*x)
        return ((w*r-gm)/r0 if gm<=w*r else -om),h0,r
    ar,h,r=side(u,w,th,1); opp,j,l=side(w,u,1-th,-1); bl=-opp
    three=gm<=min(w*r,u*l)
    if three:
        card3+=1
        need((bl-j)/2<(ar+h)/2,seed)
        rad=min(bl+j,h-ar)/2
    else:rad=(bl-ar)/2
    need(rad>0,seed);radii[seed]=rad
    if seed==820170:
        need(0<ar<bl<E and ar<(1-th)*E and gm>u*l and e==E,'two-choice family')
        need((u+e)*(l+bl/g)==d and gm-w*r+(1-r/(1-th))*ar==0,'two exact ties')
    if seed==820085:archive_params=u,w,th,gm
need(len(radii)==82 and card3==14 and min(radii,key=radii.get)==820170,'list sizes')
need(Q('0.00670548548')<radii[820170]<Q('0.00670548550') and
     all(s==820170 or x>radii[820170] for s,x in radii.items()),'two-choice limit')
print('Independent projection inequalities',cross,'fixed lists',82-card3,card3,'limiting seed 820170')
def local(label,u,w,t,gm,lo,hi,rlo,rhi):
    x0=gm/w;W=w-E;g=u+w;r=2*E/g-d/u;B=2*E+t*u-(1-t)*E
    need(0<x0<r and W>0 and d>0,label)
    # Q(U) = U*(F_{x0}(U,W)-T(U,W)). Check the increasing branch directly.
    def poly(U):return (x0+t)*U*U+(W*x0+d-B)*U+d*W
    L=(B-2*hi)/t;H=(B-2*lo)/t
    need(u<L<H<u+E and poly(L)<0<poly(H) and 2*(x0+t)*L+W*x0+d-B>0,label)
    for i,j,T in [(u,w,t),(w,u,1-t)]:
        R=2*E/g;rr=R-d/i;xx=min(rr,gm/j);hh=d*g/(i+E)
        om=(d-(j+E)*rr)*g/(j+E)
        need(min(i,j)>E and min(T,1-T)>R and rr>xx>0 and om>0,label)
        need((g-2*E)*(1-rr/(1-T))>j and j*(T+R)<g*(T+rr),label)
        need(hh>hi and hh+om>2*hi and (i==u or hh+(g-2*E)*xx>2*hi),label)
    # All inequalities below enclose a continuum, not just t=0. Here t denotes theta.
    T=Q(1,10000);C=Q(1,100000);m=L-T/t
    need(u<m and T<(1-t)*E and m+W>0,label)
    jl=1/(H+W)+2*lo/(t*(H+W)**2)-d/(t*m*m)
    jh=1/(m+W)+(2*hi+T)/(t*(m+W)**2)-d/(t*H*H)
    a0=(1-x0/(1-t))/w
    al=a0/(1+C/(w*(1-t)))**2
    need(0<jl<=jh<al/2 and jh*T<r-x0 and a0*C<jl*T,'local inversion')
    # For 0<=s<=T, x(s)=x0+J(s), alpha(s)=d*W/U(s)^2-x(s).
    a=d*W/H**2-x0-jh*T;b=d*W/m**2-x0
    need(0<a<b<t and t*(x0+d/(u+E))>b*(1-t),'moving supporting inequality')
    # Slope ratio at zero, checked by the algebraic tangent, independently of J'.
    p=d*W/H**2-x0
    low=a0*t*(L+W)/(t-p); high=a0*t*(H+W)/(t-(d*W/L**2-x0))
    need(rlo<low<high<rhi,label)
    need(C/(g-2*E)<r-x0,'tail attachment')
    print(label,'N bracket',str(float(lo)),str(float(hi)),'rho bracket',str(float(rlo)),str(float(rhi)))
    print('Moving support over [0,0.0001], local cutoff 0.00001, slope ratio > 2 throughout')
lo,hi=Q('0.01652470598255'),Q('0.016524705982555')
need(len(bounds)==164 and all(h>hi and om>2*hi and (p==(820085,1) or H>2*hi) for p,(h,om,H) in bounds.items()),'noncritical sides')
local('820085',*archive_params,lo,hi,Q('2.53100965'),Q('2.53100966'))
# Independent analytic model, use exact coefficients and D=conv{0,z,y}.
a,b=[tuple(Q(x)/1000 for x in row) for row in [(-34,326,0),(296,56,0)]]
z,y=(0,Q(1,2),Q(1,2)),(Q(1,2),0,Q(1,2))
u=dot(a,diff(z,y));w=dot(b,diff(y,z));t=dot(diff(b,a),y)/(u+w);gm=dot(a,y)+t*u-E-tau
need((u,w,t,gm)==tuple(map(Q,['.18','.12','.55','.002'])),'rational model')
local('triangle',u,w,t,gm,Q('.01687259420'),Q('.01687259422'),Q('2.47390'),Q('2.47391'))
print('PASS. Numbers bound hypotheses only. Analytic proofs are in the paper.')
