"""Reproducible discovery of witnesses. Acceptance is entirely separate, using exact arithmetic."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from propose import *
from collections import Counter
b=Q('.06');d=Q('.02')
def grid(x):return Q(round(x*10**14),10**14)
def witness(t,h):
    u,w,a,g,e=t
    if h<0:
        s=-h;j=min(e,s/a,(b-s)/(1-a))
        return -(g+s)/(u+j),[s+(1-a)*j,s-a*j,0,0]
    cand=[(-g/u,[0,0,h,h])]
    for _,i,k in options(tuple(map(float,t)),float(h)):
        j=max(-e,(h-b)/(1-a),min(e,(b-h)/a,grid(i)))
        k=min(e,(b-h-max(j*a,-j*(1-a)))/(1-a))
        m=max(0,-j,a*(k-j)-h)
        row=[m+j,m,h+m+a*j+(1-a)*k,h+m+a*(j-k)]
        cand.append((h/(u+j+w-k)-d/(u+j),row))
    return max(cand,key=lambda v:v[0])
def pack(t,nu,n,step,rounder):
    v=flip(t)
    y=-b-nu
    seq=[]
    for j in range(n):
        H=min(y+nu,b);K=min(-y+nu,b)
        lo,L=witness(t,H);neg,M=witness(v,K)
        up=-neg
        if j and lo<=prev:return
        seq.append([y,L,M[::-1]])
        if j==n-1:return seq
        l=float(y);r=float(b+nu)
        tf=tuple(map(float,t));end=float(up)
        for _ in range(60):
            mid=(l+r)/2
            if low(tf,min(float(b),mid+float(nu)))>end:l,r=l,mid
            else:l,r=mid,r
        prev=up
        y=min(b+nu,rounder(r)+step)
def case(t,nu):
    short=nu==Q('.0165')
    step=Q(1,1000000) if short else Q(1,10**12)
    rnd=(lambda x:Q(round(x*10**7),10**7)) if short else grid
    a=path(t,float(nu),float(step))
    if not a:raise ValueError('path')
    n=len(a)
    pts=[-tail(flip(t))]+[rnd(s[1]) for s in a[1:-1]]+[tail(t)]
    cuts=[-b-nu]+[rnd(p)+nu for p,x,h in a[1:]]+[b+nu]
    pairs=pack(t,nu,n,step,rnd)
    if not pairs:raise ValueError(('need lower',n))
    return dict(x=pts,y=cuts,packing=pairs)
if __name__=='__main__':
    if (D/'SHA256SUMS.txt').exists():raise RuntimeError('sealed')
    rows={}
    for n in ['0.006','0.015','0.01648','0.01649','0.0165','0.016507','0.01651','0.016524','0.0165247','0.0165247058']:
        sample=rows[n]={}
        for s,t in cases().items():
            try:sample[s]=case(t,Q(n))
            except ValueError as exc:print('failure',s,n,str(exc));raise
        print(n,Counter(len(r['x']) for r in sample.values()))
    family={'radii':{},'margins':{}}
    def tri(g):return tuple(map(Q,['.18','.12','.55',g,'.03']))
    for n in ['.006','.015','.0165','.0168','.01685','.01687','.016872','.01687259']:
        family['radii'][n]=case(tri('.002'),Q(n))
    for g in ['.002','.0021','.0025','.003','.004','.005','.008','.012']:
        if g!='.002':family['margins'][g]=case(tri(g),Q('.0165'))
    (D/'triangle.json').write_bytes((json.dumps(family,default=str,separators=(',',':'))+'\n').encode())
    (D/'certificates.json').write_bytes((json.dumps(rows,default=str,separators=(',',':'))+'\n').encode())
