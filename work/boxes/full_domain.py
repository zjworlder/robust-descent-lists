"""Third check. Start from six-dimensional raw boxes. No imports from the prior verifiers."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product, combinations
from math import lcm
from collections import Counter
import io, zipfile, hashlib, json, csv, sys

base=Path(__file__).resolve().parent
path=base/'previous.zip'
def test(a,why):
    if not a:raise ArithmeticError(why)
cert=json.loads((base/'certificates.json').read_bytes())
with zipfile.ZipFile(base/'previous.zip') as z:
        raw=[json.loads(l,parse_float=F) for l in z.read('base/sealed_predictions.jsonl').splitlines()]
        ids=[i for i,a in enumerate(csv.DictReader(z.read('base/commitment.csv').decode('utf-8-sig').splitlines())) if a['policy']=='adjust']
        faces={a['i']:a for a in json.loads(z.read('支撑面/face_bounds.json'))['rows']}
test(set(ids)==set(faces) and len(ids)==len(set(raw[i]['seed'] for i in ids))==82,'membership')
stats=Counter()
eps=F('0.03'); delta=F('.02');tau=F('.05')
def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def minus(a,b):return tuple(x-y for x,y in zip(a,b,strict=True))
def mix(a,b,t):return tuple(y+t*(x-y) for x,y in zip(a,b,strict=True))
def gens(A):
    test(list(A)==[0]*3 or sorted(A)==[-1,1,1],'domain')
    ax=[tuple(s if k==j else 0 for k in range(3)) for j in range(3) for s in [-1,1]]
    return {(0,0,0)}|{v for v in ax if dot(A,v)<=0}|{mix(a,b,F(1,2)) for a,b in combinations(ax,2) if dot(A,a)*dot(A,b)<0}
def lift(l,r,a,b):
    # Deliberately take the largest admissible shared offset.
    out=[F(0)]*3
    for j in range(3):
        if l[j] and r[j]:out[j]=min(2*eps,2*a,2*b)
    for j in range(3):
        if l[j] and not r[j]:out[j]=(a-dot(l,out))/l[j]
        if r[j] and not l[j]:out[j]=(b-dot(r,out))/r[j]
    test(0<=min(out)<=max(out)<=2*eps and dot(l,out)==a and dot(r,out)==b,'original coordinates')
    return out
def quadratic(verts,x,side):
    # f(t) = f(0) + B*t + A*t*t on a segment, t in [0,1].
    # Clear a common denominator for all data, then test the interior critical point.
    d=lcm(50,*(w.denominator for v in verts for w in v[:3]))
    n=x.numerator*(1-2*side); k=x.denominator
    z=set()
    for v in verts:
        u,w,h=[int(v[i]*d) for i in range(3)]
        a,b,c=(w if side else u),u+w,(1-2*side)*h
        Q=(a*n+d*k//50)*b-k*a*c
        test(Q>=0,'endpoint regret')
        z.add((a,b,c,Q))
    for (a,b,c,Q),(g,j,i,R) in combinations(z,2):
        A=(g-a)*(n*(j-b)-k*(i-c))
        if A>0:
            B=R-Q-A
            if -2*A<B<0:
                test(4*A*Q>=B*B,'interior regret')
                stats['interior']+=1
    stats['chords']+=len(z)*(len(z)-1)//2
def verify(i):
    src=raw[i]; seed=str(src['seed']);f=faces[i]
    test(src['seed']==f['seed'] and src['error']==eps and f['A']==src['A'],'source')
    L,R=(tuple(map(F,f[k])) for k in ['z1','z2'])
    poly=gens(src['A']);test(L in poly and R in poly and L!=R,'domain endpoints')
    e=minus(L,R)
    B,C=[tuple(-x for x in a) for a in src['estimate']]
    theta=dot(minus(C,B),R)/dot(minus(B,C),e)
    test(0<theta<1 and theta==F(f['theta_B']),'center')
    q=mix(L,R,theta)
    def original(offset):
        return tuple(tuple(x-eps+y for x,y in zip(b,off,strict=True)) for b,off in [(B,offset[:3]),(C,offset[3:])])
    def val(m):
        a,b=m
        return dot(a,e),-dot(b,e),dot(minus(b,a),q),dot(a,q)
    v={}
    for bits in product([0,2*eps],repeat=6):
        m=original(bits)
        u,w,h,g=v[bits]=val(m)
        test(min(u,w)>0 and -theta*(u+w)<h<(1-theta)*(u+w),'interior intersection')
        # Support of the two-row mixture on the FULL domain at every corner.
        for p in poly-{L,R}:
            t=minus(L,p)
            test(w*dot(m[0],t)+u*dot(m[1],t)>=0,'global support')
            stats['support']+=1
    edges=set()
    for key,pt in v.items():
        for j,b in enumerate(key):
            if b==0:
                end=v[key[:j]+(2*eps,)+key[j+1:]]
                if end[2]!=pt[2]: edges.add(tuple(sorted([pt,end],key=lambda a:a[2])))
    corners=set(v.values())
    test(min(a[2] for a in corners)==-2*eps and max(a[2] for a in corners)==2*eps,'extent')
    for sr,dct in cert.items():
        spec=dct[seed];nu=F(sr);xs,ys=[list(map(F,spec[k])) for k in ['x','y']]
        test(len(spec['packing'])==len(xs)==len(ys)-1 and ys[0]==-2*eps-nu and ys[-1]==2*eps+nu,'count')
        for a,b,x in zip(ys[:-1],ys[1:],xs,strict=True):
            test(a<b and -theta<=x<=1-theta,'coverage')
            lo,hi=a-nu,b+nu
            pts={p for p in corners if lo<=p[2]<=hi}
            for t in (lo,hi):
                for p,r in edges:
                    if p[2]<t<r[2]:
                        pts.add(mix(r,p,(t-p[2])/(r[2]-p[2])))
            test(pts and all(min(g+u*x,g+h-w*x)>tau for u,w,h,g in pts),'strict gain')
            for side in [0,1]:quadratic(pts,x,side)
            stats['slabs']+=1
        # Each report imposes a row-1 and a row-2 inequality on every d in D.
        # A positive mixture rules out serving two reports by ANY common d.
        pairs=[]
        for y,*p in spec['packing']:
            test(len(p)==2,'witness count')
            bounds=[]
            for specrow in p:
                a,b,c,d=map(F,specrow)
                m=original(lift(L,R,a,b)+lift(L,R,c,d))
                u,w,h,g=val(m)
                test(abs(F(y)-h)<=nu,'compatible')
                V=g+u*h/(u+w)
                level=max(tau,V-delta)
                bounds.append(((level-g)/u,(g+h-level)/w,m,level,u,w))
            pairs.append((max(bounds,key=lambda k:k[0]),min(bounds,key=lambda k:k[1])))
        for (_,earlier),(later,_) in combinations(pairs,2):
            a,b=later[2][0],earlier[2][1]
            u,w=later[4],earlier[5]
            thresh=w*later[3]+u*earlier[3]
            linear=tuple(w*c+u*d for c,d in zip(a,b))
            test(max(dot(linear,p) for p in poly)<thresh,'full-domain dual separation')
            stats['separated_pairs']+=1
        stats['reports']+=len(pairs)
        table[sr][len(pairs)]+=1
    stats['boxes']+=1
if __name__=='__main__':
    table={k:Counter() for k in cert}
    for k in cert:test(set(cert[k])=={str(raw[i]['seed']) for i in ids},'ids')
    for i in ids:verify(i)
    test([max(v) for v in table.values()]==[3,5,8,9,9,9,10,13,18,22],'lengths')
    test([s for s,p in cert['0.0165'].items() if len(p['x'])==9]==['820085'],'bottleneck')
    print(json.dumps(dict(counts=table,audit=stats),sort_keys=True))
