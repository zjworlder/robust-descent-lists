"""Verifier B. No imports from the proposal or the polygon proof.
Rebuild actual 2x3 rows, check full-domain projection and use piecewise cap quadratics.
"""
from pathlib import Path
import json,zipfile
from fractions import Fraction as Q
from itertools import product
from collections import Counter
base=Path(__file__).resolve().parent
e=Q(3,100);c=2*e;d=Q(1,50);tau=Q(1,20)
def ok(x,*msg):
    if not x:raise ArithmeticError(msg)
def mul(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def sub(a,b):return tuple(x-y for x,y in zip(a,b,strict=True))
def raw():
    with zipfile.ZipFile(base/'previous.zip') as z:
        rows=[json.loads(v,parse_float=Q)for v in z.read('base/sealed_predictions.jsonl').splitlines()]
        faces=json.loads(z.read('支撑面/face_bounds.json'))['rows']
    for face in faces:
        v=rows[face['i']]
        a,b=[tuple(-x for x in r) for r in v['estimate']]
        X,Y=(tuple(map(Q,face[name])) for name in ('z1','z2'))
        I=tuple(i for i in range(3) if X[i]>0 and Y[i]==0)
        J=tuple(i for i in range(3) if Y[i]>0 and X[i]==0)
        ok(len(I)==len(J)==1 and tuple(sorted(X))==tuple(sorted(Y)),'endpoints')
        A=v['A'];atoms=[tuple(Q(int(j==i)*sign)for i in range(3))for j in range(3)for sign in (-1,1)]
        pos=[r for r in atoms if mul(r,A)>0]
        verts=[r for r in atoms if r not in pos]
        if pos:
            ok(sorted(A)==[-1,1,1],'constraint')
            verts+=list({tuple((i+j)/2 for i,j in zip(r,s)) for r,s in product(verts,pos)})
        ok(X in verts and Y in verts and v['error']==e,'feasible')
        U=mul(a,sub(X,Y));W=mul(b,sub(Y,X));t=mul(sub(b,a),Y)/(U+W)
        q=tuple(x*t+(1-t)*y for x,y in zip(X,Y))
        g=mul(a,q)-e-tau;eta=c*X[I[0]]
        ok(min(U,W)>eta and min(t,1-t)>c/(U+W) and g>0,'geometry')
        def project(r,X,Y):
            out=[]
            for ds in product((-e,e),repeat=3):
                m=tuple(x+j for x,j in zip(r,ds));s=mul(m,sub(X,Y))
                ok(s>0,'slope')
                out.append([mul(m,sub(y,q))/s for y in verts])
            return [max(col)for col in zip(*out)]
        ok(all(x+y<=0 for x,y in zip(project(a,X,Y),project(b,Y,X))),'common projection')
        yield str(v['seed']), (U,W,t,g,eta), (a,b,X,Y,q)
def restore(row,p,X,Y):
    A,B=p
    # For two half-edges choose one value on the shared coordinate.
    k=max(Q(0),2*max(A,B)-c)
    offsets=tuple(k if a*b else A/a-k*(1-a)/a if a else B/b-k*(1-b)/b if b else 0 for a,b in zip(X,Y))
    ok(min(offsets)>=0 and max(offsets)<=c and mul(offsets,X)==A and mul(offsets,Y)==B,'raw membership')
    return tuple(m-e+o for m,o in zip(row,offsets))
def intervals(packing,nu,data):
    a,b,X,Y,q=data
    intervals=[]
    for y,*matrices in packing:
        lo=[];hi=[]
        for record in matrices:
            vals=list(map(Q,record))
            f=restore(a,vals[:2],X,Y);g=restore(b,vals[2:],X,Y)
            u=mul(f,sub(X,Y));w=mul(g,sub(Y,X));h=mul(sub(g,f),q)
            ok(abs(Q(y)-h)<=nu,'observation')
            z=tuple(v+(x-r)*h/(u+w) for v,x,r in zip(q,X,Y))
            peak=mul(g,z)
            ok(peak==mul(f,z) and min(z)>=0,'peak')
            level=max(tau,peak-d)
            lo.append((level-mul(f,q))/u)
            hi.append((mul(g,q)-level)/w)
        intervals.append((Q(y),max(lo),min(hi)))
    ok(all(i<=j for y,i,j in intervals),'nonempty relaxed bounds')
    for i,(y,l,r) in enumerate(intervals):
        for Y0,L,R in intervals[i+1:]:ok(r<L and y<Y0,'pairwise contradiction')
    return intervals
def positive_on_unit(f):
    left=f(Q(0));right=f(Q(1));mid=f(Q(1,2))
    a=2*(left+right-2*mid);b=right-left-a
    ok(min(left,right)>=0,'boundary loss')
    if a>0 and -2*a<b<0:ok(4*a*left>=b*b,'stationary loss')
def half(params,x,H):
    u,w,t,g,eta=params
    # Gain at displacement x. For x<0 the required extra row level at q is s.
    s=max(0,-H)
    ok(g+u*x+s+x*min(eta,s/t,(c-s)/(1-t))>0 if x<0 else g+u*x>0,'gain')
    # For any compatible matrix, h <= min(H,C). Check even on excess slope pairs.
    total=0
    for l,r,a in [(u-eta,u,1-t),(u,u+eta,-t)]:
        for m,n,b in [(w-eta,w,1-t),(w,w+eta,-t)]:
            def cap(U,W):return c+a*(U-u)+b*(W-w)
            knots={l,r}
            for W in (m,n):
                k=u+(H-c-b*(W-w))/a
                if l<k<r:knots.add(k)
            nodes=sorted(knots)
            for p,q in zip(nodes,nodes[1:]):
                lines=[(0,m),(0,n)]
                slope=-a/b; offset=w+(H-c+a*u)/b
                if m<=slope*(p+q)/2+offset<=n:lines.append((slope,offset))
                for j,k in lines:
                    def val(s):
                        U=p+(q-p)*s;W=j*U+k
                        return (x*U+d)*(U+W)-U*min(H,cap(U,W))
                    positive_on_unit(val)
                    total+=1
    return total
def run():
    cert=json.loads((base/'certificates.json').read_bytes())
    items={};polys=0;cnt=0;pairs=0
    for seed,tup,data in raw():
        u,w,t,g,f=tup
        rev=w,u,1-t,g,f
        for n,allcases in cert.items():
            r=allcases[seed];nu=Q(n)
            intervals0=intervals(r['packing'],nu,data)
            X=list(map(Q,r['x']));Y=list(map(Q,r['y']))
            ok(len(intervals0)==len(X)==len(Y)-1 and Y[0]==-c-nu and Y[-1]==c+nu,'size')
            for x,p,q in zip(X,Y,Y[1:]):
                ok(-t<=x<=1-t and p<q,'ranges')
                polys+=half(tup,x,min(c,q+nu))+half(rev,-x,min(c,-p+nu))
            pairs+=len(X)*(len(X)-1)//2
            cnt+=1;items[n,seed]=intervals0
    tri=json.loads((base/'triangle.json').read_bytes())
    for key,specs in tri.items():
        for arg,spec in specs.items():
            nu,g=(Q(arg),Q('.002')) if key=='radii' else (Q('.0165'),Q(arg))
            # Add the same scalar to every nominal entry. Both unit endpoints move equally.
            a,b=[tuple(Q(k,1000)+g-Q('.002') for k in r)for r in [(-34,326,0),(296,56,0)]]
            X=(0,Q(1,2),Q(1,2));Y=(Q(1,2),0,Q(1,2))
            u=mul(a,sub(X,Y));w=mul(b,sub(Y,X));t=mul(sub(b,a),Y)/(u+w)
            q=tuple(x*t+y*(1-t) for x,y in zip(X,Y))
            ok(mul(a,q)==mul(b,q)==g+tau+e and min(t,1-t)>c/(u+w) and min(u,w)>e,'triangle support')
            # Only zero lies off the edge. Every mixture is positive at q.
            J=intervals(spec['packing'],nu,(a,b,X,Y,q))
            pts=list(map(Q,spec['x']));cuts=list(map(Q,spec['y']))
            ok(len(pts)==len(J)==len(cuts)-1 and cuts[0]==-c-nu and cuts[-1]==c+nu,'triangle size')
            for x,p,r in zip(pts,cuts,cuts[1:]):
                ok(-t<=x<=1-t and p<r,'triangle range')
                polys+=half((u,w,t,g,e),x,min(c,r+nu))+half((w,u,1-t,g,e),-x,min(c,-p+nu))
            pairs+=len(pts)*(len(pts)-1)//2;cnt+=1
    print('Verifier B: cases',cnt,'pairs',pairs,'one-variable tests',polys)
    return items
if __name__=='__main__':run()
