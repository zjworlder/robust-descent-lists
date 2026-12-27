"""Verifier A. Rational endpoint polygons, clipped product edges, homogeneous quadratic tests.
Only Python standard library. Does not import the discovery program.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import lcm
import csv,hashlib,zipfile,json
root=Path(__file__).resolve().parent
B=F(3,50);D=F(1,50);T=F(1,20)
def check(ok,label):
    if not ok:raise ValueError(label)
def dot(a,b):return sum(u*v for u,v in zip(a,b,strict=True))
def delta(x,y):return tuple(i-j for i,j in zip(x,y,strict=True))
def records():
    p=root/'previous.zip'
    check(hashlib.sha256(p.read_bytes()).hexdigest()=='c61f7930c91fbbc9cfa884683da0045b4e016349892fcba0c724ad0c619bc05c','source')
    with zipfile.ZipFile(p) as f:
        z=json.loads(f.read('支撑面/face_bounds.json'))['rows']
        r=[json.loads(l,parse_float=F)for l in f.read('base/sealed_predictions.jsonl').splitlines()]
        ids=[i for i,x in enumerate(csv.DictReader(f.read('base/commitment.csv').decode('utf-8-sig').splitlines())) if x['policy']=='adjust']
    check([j['i'] for j in z]==ids and len(ids)==82,'indices')
    out={}
    for j in z:
        s=r[j['i']];A,C=[tuple(-x for x in a)for a in s['estimate']]
        z1,z2=[tuple(map(F,j[k]))for k in ['z1','z2']]
        check(s['seed']==j['seed'] and s['error']==B/2,'identity')
        check((sorted(z1)==sorted(z2)==[0,0,1] or sorted(z1)==sorted(z2)==[0,F(1,2),F(1,2)]) and z1!=z2,'form')
        u=dot(A,delta(z1,z2));w=dot(C,delta(z2,z1));t=dot(delta(C,A),z2)/(u+w)
        e=B*max(z1);g=dot(A,z2)+u*t-B/2-T
        check(min(u,w)>e and min(t,1-t)>B/(u+w) and g>0,'interior')
        out[str(s['seed'])]=u,w,t,g,e
    check(len(out)==82,'seeds')
    return out
def polygons(e):
    v=[(0,0),(e,0),(B,B-e),(B,B),(B-e,B),(0,e)]
    v=list(dict.fromkeys(v))
    nodes=list(product(v,repeat=2))
    def idx(i,j):return i*len(v)+j
    edges=[(idx(i,j),k)for i,j in product(range(len(v)),repeat=2)
           for k in [idx((i+1)%len(v),j),idx(i,(j+1)%len(v))]]
    return [a+b for a,b in nodes],edges
def point(row,tup):
    u,w,t,g,e=tup
    a,b,c,d=row
    return u+a-b,w+d-c,t*(c-a)+(1-t)*(d-b),t*a+(1-t)*b
def quad(values,x):
    # For z_i=(U,W,h,1) in integer homogeneous coordinates test Q on every pair.
    xx=x.numerator;den=x.denominator
    rr=[]
    for U,W,h,s in values:
        a=50*xx*U+den*s; b=U+W; c=50*den*U
        q=a*b-c*h
        check(q>=0,'regret at a vertex')
        rr.append((a,b,c,h,q))
    for (a,b,c,h,q),(aa,bb,cc,hh,qq) in combinations(rr,2):
        m=a*bb+aa*b-c*hh-cc*h
        if m<0:check(m*m<=4*q*qq,'regret on a chord')
def clipped(verts,edges,L,H):
    v={a for a in verts if L<=a[2]<=H}
    for i,j in edges:
        a,b=verts[i],verts[j]
        if a[2]>b[2]:a,b=b,a
        for h in (L,H):
            if a[2]<h<b[2]:
                p=(h-a[2])/(b[2]-a[2])
                v.add(tuple(x+p*(y-x)for x,y in zip(a,b)))
    check(v,'empty clip')
    return v
def upper(tup,nu,spec,stats):
    u,w,t,g,e=tup
    pts,edges=polygons(e);verts=[point(y,tup)for y in pts]
    cuts=list(map(F,spec['y']));xs=list(map(F,spec['x']))
    check(len(cuts)==len(xs)+1 and cuts[0]==-B-nu and cuts[-1]==B+nu,'extent')
    check(all(a<b for a,b in zip(xs,xs[1:])) and xs[0]>=-t and xs[-1]<=1-t,'actions')
    for p,q,x in zip(cuts,cuts[1:],xs):
        check(p<q,'order')
        vv=clipped(verts,edges,p-nu,q+nu);rows=set()
        for U,W,h,E1 in vv:
            check(min(g+E1+U*x,g+E1+h-W*x)>0,'strict gain')
            s=lcm(U.denominator,W.denominator,h.denominator)
            rows.add((int(s*U),int(s*W),int(s*h),s))
        quad(rows,x);quad([(W,U,-h,s)for U,W,h,s in rows],-x)
        stats['slabs']+=1;stats['points']+=len(vv);stats['quadratics']+=len(rows)*(len(rows)-1)
def lower(tup,nu,spec,stats):
    u,w,t,g,e=tup
    prev=None;last=None
    check(len(spec['packing'])==len(spec['x']),'matching count')
    for report,first,second in spec['packing']:
        y=F(report)
        check(last is None or last<y,'report ordering');last=y
        lo,hi=-t,1-t
        for p in [first,second]:
            row=tuple(map(F,p));a,b,c,d=row
            check(len(row)==4 and 0<=min(row)<=max(row)<=B and max(abs(a-b),abs(c-d))<=e,'realizable rows')
            U,W,h,E1=point(row,tup)
            check(abs(y-h)<=nu,'common report')
            # Relax strict gains here. Strict separation survives this relaxation.
            lo=max(lo,(-g-E1)/U,h/(U+W)-D/U)
            hi=min(hi,(g+E1+h)/W,h/(U+W)+D/W)
        check(lo<=hi and (prev is None or prev<lo),'strict packing')
        prev=hi;stats['reports']+=1
def run():
    inputs=records()
    cert=json.loads((root/'certificates.json').read_bytes())
    counts={};stats=Counter()
    for n,boxes in cert.items():
        check(set(boxes)==set(inputs),'coverage')
        freq=Counter()
        for seed,r in boxes.items():
            try:
                upper(inputs[seed],F(n),r,stats)
                lower(inputs[seed],F(n),r,stats)
            except Exception as exc:raise RuntimeError((n,seed,str(exc))) from exc
            freq[len(r['x'])]+=1
        counts[n]=dict(sorted(freq.items()))
        print(n,counts[n], 'max',max(freq), 'seeds',[s for s,r in boxes.items()if len(r['x'])==max(freq)][:3])
    tri=json.loads((root/'triangle.json').read_bytes())
    for key,rows in tri.items():
        vals=[]
        for h,spec in rows.items():
            nu,g=(F(h),F('.002')) if key=='radii' else (F('.0165'),F(h))
            tup=F('.18'),F('.12'),F('.55'),g,F('.03')
            upper(tup,nu,spec,stats);lower(tup,nu,spec,stats)
            vals.append(len(spec['x']))
        print('triangle',key,vals)
    print('Verifier A',dict(stats))
    return counts,dict(stats)
if __name__=='__main__':run()
