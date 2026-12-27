"""Exact two-band volume study from the section table (Python standard library)."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import product,combinations
import csv, json, sys
root=Path(__file__).resolve().parent
T=F('0.05');D=F('0.02');nu=F('0.0165')
def ck(c,msg):
    if not c:raise ValueError(msg)
def out(x):return f'{float(x):.12f}'
cap=F('0.0025995051401475682')
basis=6*sum(F(v)/F(i,2) for i,v in zip([7,9,11,13],[1,-3,3,-1]))
def weight(e,s):
    a,c,b=(F(k,100) for k in s)
    t=max(F(0),min((e-a)/(c-a),(b-e)/(b-c)))
    return 10*t**3-15*t**4+6*t**5
def measures():
    conf=[(24,38,56),(44,61,77),(66,83,98)]
    sec=list(csv.DictReader((root/'sections.csv').read_text().splitlines()))
    ck(len(sec)==242,'stations')
    e,y,h=[],[],[]
    for j,b in enumerate(sec,1):
        eta,z,x0,x1=[F(b[k]) for k in ['eta','y_m','x01_m','x99_m']]
        ck(int(b['station'])==j and x0<x1 and (not e or (eta>e[-1] and z>y[-1])),'table')
        e.append(eta);y.append(z)
        h.append([cap*((x1-x0)*F(50,49))**2*basis*weight(eta,s) for s in conf])
    for j,cut in enumerate([F('.50'),F('.715')]):
        n=min(range(len(e)),key=lambda k:abs(e[k]-cut))
        data=list(zip(y,h))
        split=y[-1]*cut
        k=next(i for i,v in enumerate(y) if v>=split)
        factor=(split-y[k-1])/(y[k]-y[k-1])
        add=(split,[a+(b-a)*factor for a,b in zip(h[k-1],h[k])])
        for tag,bound,pts in [('station',n,data),('interpolated',k,data[:k]+[add]+data[k:])]:
            V=[[sum((z-t)*(b[col]+a[col])/2 for (t,a),(z,b) in zip(part,part[1:])) for col in [j,j+1]] for part in [pts[:bound+1],pts[bound:]]]
            yield j,tag,n+1,e[n],V
# A list of test designs, not a search. Each entry has radius in percent, model,
# shifts in 1e-4, report cutoffs in 1e-3 and internal lower witnesses in 1e-3.
cases=[
 (0,'box',[0],[],[]),
 (3,'box',[0],[],[]),
 (6,'box',[-100,100],[0],[]),
 (9,'box',[-220,3,228],[-24,24],[0]),
 (12,'box',[-375,-185,0,195,383],[-60,-20,20,60],[-49,0,49]),
 (12,'balanced',[-361,-117,126,371],[-49,0,49],[-30,30])]
def limit(t,r,c,x):
    # Is t/(2m)-D/(cm-t) <= x throughout the exact conditional m interval?
    # If so, the resulting convex quadratic has a nonnegative minimum.
    lo=1-r+abs(t);hi=1+r-abs(t)
    def g(m):return (2*m*x-t)*(c*m-t)+2*m*D
    A=2*x*c;B=2*D-2*x*t-t*c
    pts=[lo,hi]
    if A>0 and lo<-B/(2*A)<hi:pts.append(-B/(2*A))
    return min(g(m) for m in pts)>=0
def bracket(a,b,f):
    ck(f(a) and not f(b),'bisection bracket')
    for _ in range(56):
        m=(a+b)/2
        if f(m):a=m
        else:b=m
    ck(f(a) and not f(b),'final bracket')
    return a,b
def thresholds(c,d):
    # One-action endpoint in r and the last two-action noise at r=6%.
    a,b=bracket(F(0),F('.12'),lambda r:r<=D/(c-r)+D/(d-r))
    r=F('.06')
    l,u=bracket(-r,r,lambda t:limit(t,r,c,-r/2+D/(d-r)))
    v,w=bracket(-r,r,lambda t:limit(t,r,d,-r/2+D/(c-r)))
    h,k=(l+v)*(c+d)/4,(u+w)*(c+d)/4
    ck(0<a<b<r and nu<h<k and max(k-h,b-a)<F('1e-16'),'threshold')
    return dict(rho1=[str(a),str(b)],nu2=[str(h),str(k)],approx=[out(a),out(h)])
def pairs(t,r,tag):
    return [F(1)] if tag=='balanced' else sorted({1-r+abs(t),1+r-abs(t)})
def polys(r,tag,low,high):
    knots=sorted({low,high,max(low,min(F(0),high))})
    return [(m,t) for t in knots for m in pairs(t,r,tag)]
def gains(m,t,x,p,q):
    a=(m-t)*(F(1,2)+x);b=(m+t)*(F(1,2)-x)
    return ((1-p)*a+p*b,q*a+(1-q)*b)
def edge_min(f,z):
    best=min(map(f,z))
    for a,b in combinations(z,2):
        C=f(a);E=f(b)
        A=2*(C+E)-4*f(tuple((s+t)/2 for s,t in zip(a,b)))
        B=E-C-A
        if A>0 and -2*A<B<0:best=min(best,C-B*B/(4*A))
    return best
def one(p,q,case):
    rr,tag,xx,yy,zz=case
    r=F(rr,100);c=1-2*p;d=1-2*q;K=1-p-q
    ck(F('.92')<min(c,d) and max(c,d)<1,'slope')
    xs=[F(x,10000) for x in xx]
    end=K*r+nu
    ys=[-end]+[F(y,1000) for y in yy]+[end]
    lower=[-end]+[F(z,1000) for z in zz]+[end] if len(xs)>1 else [F(0)]
    ck(len(lower)==len(xs)==len(ys)-1 and all(abs(x)<F('.5') for x in xs),'lengths')
    slabs=[];outer=[];sep=[];last=None
    for l,u,x in zip(ys,ys[1:],xs):
        low=max(-r,(l-nu)/K);high=min(r,(u+nu)/K)
        ck(low<=high and l<u,'cover')
        pts=polys(r,tag,low,high)
        margin=min(min(gains(m,t,x,p,q))-T for m,t in pts)
        ck(margin>0,'strict gain')
        def loss(z):
            m,t=z
            return 2*m*(D+gains(m,t,x,p,q)[side])-m*m+t*t
        rg=[]
        for side in range(2):rg.append(edge_min(loss,pts))
        ck(min(rg)>=0,('upper',case,l,u,x,out(min(rg))))
        # Second route. The two envelope tests contain no chord calculations.
        if tag=='box':
            ck(limit(high,r,c,x) and limit(-low,r,d,-x),'monotone slice test')
        slabs.append(dict(a=str(l),b=str(u),x=str(x),gain_slack=out(margin),regret_slack_lower=out(min(rg)/(2*(1+r)))))
    for y in lower:
        low=max(-r,(y-nu)/K);high=min(r,(y+nu)/K)
        ck(low<=high,'nonempty report')
        cuts=[]
        for t in [low,high]:
            for m in pairs(t,r,tag):
                ck(abs(K*t-y)<=nu and abs(m-1)+abs(t)<=r and (tag=='box' or m==1),'realizable')
                h=t/(2*m);L=h-D/(c*m-t);U=h+D/(d*m+t)
                cuts.append((L,U,m,t))
        a=max(cuts,key=lambda s:s[0]);b=min(cuts,key=lambda s:s[1])
        ck(a[0]<=b[1] and (last is None or a[0]>last),('packing',rr,tag,y))
        if last is not None:sep.append(a[0]-last)
        outer.append(dict(y=str(y),lo=out(a[0]),hi=out(b[1]),left_mt=list(map(str,a[2:])),right_mt=list(map(str,b[2:]))))
        last=b[1]
    return dict(model=tag,rho=rr,size=len(xs),slabs=slabs,obstruction=outer,separation=out(min(sep)) if sep else None)
def run():
    records={}
    for j,tag,n,e,V in measures():
        a,b=V;p=a[1]/sum(a);q=b[0]/sum(b)
        records[f'{j+1}_{tag}']=dict(nearest_station=n,eta=str(e),V=[[out(x) for x in v] for v in V],
            p=str(p),q=str(q),summary=[out(z) for z in (p,q,1-p-q)],threshold=thresholds(1-2*p,1-2*q),cases=[one(p,q,v) for v in cases])
    return records
if __name__=='__main__':
    a=run()
    for k,d in a.items():print(k,d['summary'],d['threshold']['approx'],[i['size'] for i in d['cases']])
    data=(json.dumps(a,indent=2)+'\n').encode()
    dest=root/'wing_certificates.json'
    if '--write' in sys.argv and not (root/'SHA256SUMS.txt').exists():dest.write_bytes(data)
    ck(data==dest.read_bytes(),'mismatch')
    print('Verified',sha256(data).hexdigest())
