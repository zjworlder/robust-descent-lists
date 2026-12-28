"""Alternative checks on held-out radii, finite sweep, inverse formulas and action decisions."""
from pathlib import Path
import sys,hashlib,csv,json,math
from fractions import Fraction as F
from collections import Counter
from statistics import median
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from bench import inputs,case,levels,sub,focus
import full_domain as full
from sample import scenarios
data=root/'measured'
def rows(p):return list(csv.DictReader((data/(p+'.csv')).read_text().splitlines()))
def ok(p):
    if not p:raise ArithmeticError('replication')
def counts():
    dat=inputs()
    b=rows('bench');keys={(int(r['repeat']),r['seed'],r['radius']) for r in b}
    ok(len(b)==len(keys)==1223 and keys=={(0,k,s) for k in dat for s in levels}|{(j,k,s) for j in range(1,6) for k in focus for s in sub})
    cert={s:{} for s in levels};results={}
    for r in b:
        k,s=r['seed'],r['radius']; n=int(r['count'])
        ok(r['status']=='ok' and n==int(r['slabs'])==int(r['reports']))
        ok(int(r['total_ns'])==sum(int(r[j+'_ns'])for j in ['gen','polygon','cap']) and int(r['total_ns'])>0)
        if k not in cert[s]:
            spec=case(dat[k][0],F(s))
            cert[s][k]=spec
            results[k,s]=len(spec['x'])
        ok(n==results[k,s] and r['sha256']==hashlib.sha256(json.dumps(cert[s][k],default=str,sort_keys=True).encode()).hexdigest())
    for k in dat:
        ns=[results[k,s] for s in sorted(levels,key=F)]
        ok(ns==sorted(ns))
    full.cert=cert;full.table={s:Counter() for s in levels}
    for i in full.ids:full.verify(i)
    ok([max(full.table[s]) for s in levels]==[3,5,8,9,9,9,10,13,18,22,3,9,10,14])
    ok(full.stats['slabs']==full.stats['reports']==3631)
    print('raw six-dimensional',dict(full.stats),flush=True)
    # A maximal fiber contains the first contrast in it. Test just windows starting
    # at a sampled contrast. An open report component has a subset of an endpoint fiber.
    samp=rows('sample')
    ok(len(samp)==60 and {(r['seed'],r['radius'],int(r['knots']))for r in samp}=={(k,s,j) for k in focus for s in sub for j in (17,65,257,1025)})
    for r in samp:
        k,s=r['seed'],r['radius'];nu=F(s)
        mat=sorted(scenarios(dat[k][0],nu,int(r['knots'])-1))
        # Sliding range [t,t+2nu] with monotone deques.
        from collections import deque
        lo=deque();hi=deque();intervals=[];j=0
        for i,(v,_,_) in enumerate(mat):
            while j<len(mat) and mat[j][0]<=v+2*nu:
                while lo and mat[lo[-1]][1]<=mat[j][1]:lo.pop()
                while hi and mat[hi[-1]][2]>=mat[j][2]:hi.pop()
                lo.append(j);hi.append(j);j+=1
            while lo[0]<i:lo.popleft()
            while hi[0]<i:hi.popleft()
            l=mat[lo[0]][1];h=mat[hi[0]][2];ok(l<=h);intervals.append((l,h))
        # Right-to-left greedy.
        p=None;n=0
        for l,h in sorted(intervals,reverse=True):
            if p is None or h<p:p=l;n+=1
        ok(n==int(r['lower'])<=results[k,s] and int(r['matrices'])==len(mat))
    print('reverse sweep',len(samp),flush=True)
counts()
