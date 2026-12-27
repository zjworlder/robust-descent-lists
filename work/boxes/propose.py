"""Numerical location of candidate rational certificates, never used for acceptance."""
from pathlib import Path
from fractions import Fraction as Q
from math import sqrt
import csv,sys
D=Path(__file__).resolve().parent
A=D
def cases():
    s=list(csv.DictReader((A/'sides.csv').read_text(encoding='utf-8-sig').splitlines()))
    return {int(r['seed']):tuple(Q(r[k]) for k in ['u','w','theta','gamma','eta']) for r in s[::2]}
def flip(t):
    u,w,a,g,e=t
    return w,u,1-a,g,e
def tail(t):
    u,w,a,g,e=t
    return Q('.06')/(u+w)-Q('.02')/u
def gain(t,H):
    u,w,a,g,e=t
    s=max(-H,0)
    return -(g+s)/(u+min(e,s/a,(.06-s)/(1-a)))
def options(t,H):
    u,w,a,g,e=t
    if H<0:return []
    b=.06-H
    u0=u-min(e,b/(1-a));left=u+e-b/(1-a)
    u1=u+min(e,b/a)
    split=u+(b-(1-a)*e)/a
    cand=[]
    def put(U):
        W=w-max(0,min(e,(b-max(a*(U-u),(1-a)*(u-U)))/(1-a)))
        cand.append((H/(U+W)-.02/U, U-u,w-W))
    put(u0); put(u)
    for L,R,s,c in [(max(u0,left),u,1,w-e),(u,min(u1,split),1,w-e),(max(u,split),u1,1/(1-a),w-(b+a*u)/(1-a))]:
        if L>R:continue
        put(L);put(R)
        z=sqrt(H*s/.02)-s
        if z and L<c/z<R:put(c/z)
    return cand
def low(t,H):
    if H>=.06:return .06/(t[0]+t[1])-.02/t[0]
    return max([gain(t,H)]+[x[0] for x in options(t,H)])
def path(ts,nu=.0165,margin=2e-9):
    t=tuple(map(float,ts));v=flip(t)
    r=float(tail(ts));l=float(tail(flip(ts)))
    d=2*nu; p=-.06-d
    result=[]
    for j in range(100):
        b=-low(v,min(.06,-p))
        if b>=r-1e-14:
            result.append((p,r,.06));return result
        x=b if j==0 else b-margin
        L=p;R=.06
        for i in range(57):
            c=(L+R)/2
            if low(t,c+d)<=x:L=c
            else:R=c
        end=L-margin
        result.append((p,x,end))
        if end<=p:return None
        p=end
if __name__=='__main__':
    from collections import Counter
    ct=Counter()
    for s,t in cases().items():
        pp=path(t)
        ct[len(pp) if pp else -1]+=1
        if not pp or len(pp)>=5:
            print(s, len(pp) if pp else '-',[(round(p,7),round(x,7))for p,x,_ in pp] if pp else '')
    print(ct)
