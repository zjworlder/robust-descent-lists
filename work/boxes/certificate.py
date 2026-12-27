"""Check algebraic certificates on recorded rational inputs. Python 3.12, standard library.
No external calls. The program never generates a design or evaluates an objective.
The enclosing archive contains the original rows and their earlier verification.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import Counter
import io,hashlib,csv,json,zipfile
ROOT=Path(__file__).resolve().parent
ARCHIVE=ROOT/'previous.zip'
PREVIOUS='c61f7930c91fbbc9cfa884683da0045b4e016349892fcba0c724ad0c619bc05c'
E=F('0.03');TAU=F('0.05');d=F('0.02')
lo=F('0.01652470598255');hi=F('0.016524705982555')
levels=[F(t) for t in ['0.015','0.0165','0.016524','0.0165247']]
def check(t,why):
    if not t:raise ValueError(why)
def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def sub(a,b):return tuple(x-y for x,y in zip(a,b,strict=True))
def vertices(A):
    # Extreme points of the signed unit octahedron clipped by A x <= 0.
    rays=[tuple(F(h*(j==i)) for j in range(3)) for h in (1,-1) for i in range(3)]
    good=[v for v in rays if dot(v,A)<=0]
    if not any(A):return good
    check(sorted(A)==[-1,1,1],A)
    cuts={tuple((x+y)/2 for x,y in zip(v,w)) for v in good for w in rays if dot(w,A)>0}
    return good+sorted(cuts)
def read():
    check(hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()==PREVIOUS,'input archive')
    with zipfile.ZipFile(ARCHIVE) as z:
        def text(n):return z.read(n).decode('utf-8-sig')
        def tab(n):return list(csv.DictReader(text(n).splitlines()))
        raw=[json.loads(s,parse_float=F) for s in text('base/sealed_predictions.jsonl').splitlines()]
        face=json.loads(text('支撑面/face_bounds.json'))['rows']
        menu=tab('menu_certificates.csv');scope=tab('base/commitment.csv')
    check(len(raw)==len(scope)==960 and len(menu)==len(face)==82,'source lengths')
    ids=[i for i,v in enumerate(scope) if v['policy']=='adjust']
    check(ids==[r['i'] for r in face] and len(set(ids))==82,'selection')
    return [(raw[i],a,m) for i,a,m in zip(ids,face,menu,strict=True)]
def validate_face(raw,f,m):
    s=raw['seed']
    check(s==f['seed']==int(m['seed']) and f['i']==int(m['i']) and E==raw['error'],'identifiers')
    X,Y=[tuple(map(F,f[k])) for k in ('z1','z2')]
    G=vertices(raw['A'])
    check(X in G and Y in G and min(X+Y)>=0 and sum(X)==sum(Y)==1,'endpoints')
    A,B=[tuple(-v for v in row) for row in raw['estimate']]
    diff=sub(X,Y);u=dot(A,diff);w=-dot(B,diff);g=u+w;t=dot(sub(B,A),Y)/g
    eta=E*sum(map(abs,diff));v=dot(A,Y)+t*u;gm=v-E-TAU
    check(v==dot(B,Y)-t*w and (u,w,t,eta,gm)==tuple(F(m[k]) for k in ('u','w','theta','eta','gamma')),'parameters')
    check(min(u,w)>eta and min(t,1-t)>2*E/g and gm>0,'interior')
    lam=w/g
    indicator=[int(x+y>0) for x,y in zip(X,Y)]
    check(all(lam*dot(A,q)+(1-lam)*dot(B,q)-E*dot(indicator,q)<=v-E for q in G),'nominal support')
    check(d<4*E*lam*(1-lam),'two incompatibles')
    # Reprove the supporting face for any combination of rows, including the mixed witnesses.
    def extremals(row):
        for sign in product((-E,E),repeat=3):
            z=tuple(x+y for x,y in zip(row,sign))
            yield dot(z,diff),[dot(z,sub(q,X)) for q in G]
    for (U,az),(negW,bz) in product(extremals(A),extremals(B)):
        check(U>0>negW and all(U*b<=negW*a for a,b in zip(az,bz)),('face',s))
    if s==820085:check(X==(0,F(1,2),F(1,2)) and Y==(F(1,2),0,F(1,2)),s)
    if s==820170:check(X==(0,F(1,2),F(1,2)) and Y==(F(1,2),F(1,2),0),s)
    return u,w,t,gm,eta
def critical(u,w,t,z,eta):
    B=w-eta;g=u+w
    check(eta==E and z>0 and z<2*E/g-d/u,'active gain')
    def U(n):return u+(2*E-(1-t)*eta-2*n)/t
    def err(n):return (U(n)+B)*(z+d/U(n))-2*n
    m=U(hi);M=U(lo)
    check(err(lo)>0>err(hi) and u<m<M<u+eta,'root enclosure')
    a=d*B/M**2-z;b=d*B/m**2-z
    check(0<a<b<t,'positive derivative in U and large root')
    k1=a/(t-a);k2=b/(t-b)
    check((1+k1)*(z+d/(u+eta))-k2*(1-t)>0,'L increases in W')
    check((1+k2)*(g+2*eta)*z<lo,'L0')
    check(1+k2<2,'left slope bound')
    # M* is feasible and the two witness rows have slopes U*, B.
    check(0<2*(m-u)<2*(M-u)<2*E and B>0,'membership')
    band=F('0.01');lower=m-band/t
    check(lower>u and band<(1-t)*E,'perturbed witness range')
    der_lo=1/(M+B)+2*lo/(t*(M+B)**2)-d/(t*lower**2)
    check(der_lo>3 and 9*w>1,'disjoint reports separated by factor three')
    l1=1/(M+B)+2*lo/(t*(M+B)**2)-d/(t*m**2)
    l2=1/(m+B)+2*hi/(t*(m+B)**2)-d/(t*M**2)
    check((1+k1)*(m+B)*l1<=1<=(1+k2)*(M+B)*l2,'tangent consistency')
    A=(1-z/(1-t))/w
    check(F('2.53100965')<A/l2<A/l1<F('2.53100966'),'growth constant')
    return dict(n_lower=lo,n_upper=hi,U_lower=m,U_upper=M,W=B,theta=t,
                k_lower=k1,k_upper=k2,root_sign_lower=err(lo),root_sign_upper=err(hi),
                low_derivative=A,high_derivative_lower=l1,high_derivative_upper=l2,
                ratio_lower=A/l2,ratio_upper=A/l1,derivative_over_band_lower=der_lo)
def side(s,o,u,w,t,gm,e):
    g=u+w;R=2*E/g;r=R-d/u;z=min(r,gm/w);D=g-2*e;k=1-r/(1-t)
    h=d*g/(u+e);omega=(d-(w+e)*r)*g/(w+e);b=w/k
    check(0<z<=r<R and w/g*(t+R)<=t+r and D>b>0,'outer and grid')
    check(h>hi and omega>0 and h+omega>2*hi,'center and overshoot')
    special=(s,o)==(820085,'+')
    H=2*lo if special else h+D*z
    check(special or H>2*hi,'segment estimate')
    if z==r:check(gm>w*r,'strict gain without central correction')
    return dict(seed=s,side=o,u=u,w=w,theta=t,gamma=gm,eta=e,r=r,x0=z,dmin=D,b=b,
         h0=h,omega=omega,H=H,exception=int(special),margin=D-b,overlap=h+omega-2*hi)
def length(q,nu):
    # Count intervals from the explicit geometric progression, not candidate points.
    if q['r']==q['x0']:return 1
    W=q['H']-2*nu;D=q['dmin'];b=q['b']
    check(W>0 and D>b>0,'positive start')
    # z_j = W*((D/b)^j-1)/(D-b) until it reaches r-x0.
    j=0
    while W*((D/b)**j-1)<(q['r']-q['x0'])*(D-b):
        j+=1
        check(j<=100,'unexpected count')
    return 1+j+int(q['h0']<2*nu)
def pair(m,u,w,t,gm,e):
    r=F(m['right_shift']);l=F(m['left_shift']);a=F(m['right_after']);b=F(m['left_before'])
    check(0<a<b<e==E and 0<a<(1-t)*E,'two response witness membership')
    check(a*(1-r/(1-t))==w*r-gm and gm>u*l,'gain boundary')
    check((u+e)*l+(u+e)*b/(u+w)==d,'regret boundary')
    check((b-a)/2==F(m['strict_radius']),'two response radius')
    return (b-a)/2
def run():
    sides=[];cap=[];old=[]
    for raw,f,m in read():
        s=raw['seed'];u,w,t,gm,e=validate_face(raw,f,m)
        p=side(s,'+',u,w,t,gm,e);q=side(s,'-',w,u,1-t,gm,e)
        sides.extend([p,q])
        if s==820085:root=critical(u,w,t,p['x0'],e)
        if s==820170:two=pair(m,u,w,t,gm,e)
        check(F(m['right_shift'])==p['r'] and F(m['left_shift'])==q['r'],'endpoint')
        is_three=gm<=min(w*p['r'],u*q['r'])
        check(int(m['K'])==2+int(is_three),'cardinality')
        old.append((s,F(m['strict_radius'])))
        cap.append(dict(seed=s,K=int(m['K']),**{str(float(n)):1+length(p,n)+length(q,n) for n in levels}))
    check(all(s==820170 or v>two for s,v in old),'original radius')
    check(len(sides)==164 and sum(q['exception'] for q in sides)==1,'scope')
    summary={'root':root,'minimum_list_radius':two,'scope':len(cap),'ordinary_sides':163,
        'regular_H_min':min(q['H'] for q in sides if not q['exception']),
        'min_D_minus_b':min(q['margin'] for q in sides),'min_center_overlap':min(q['overlap'] for q in sides),
        'counts':[]}
    for n in levels:
        a=F(0);cnt=0
        while a<=F('0.01'):
            cnt+=1;a=2*(hi-n)+3*a
        key=str(float(n))
        upper=max(v[key] for v in cap)
        lower=max(cnt,3)
        check(lower<=next(v[key] for v in cap if v['seed']==820085)<=upper,'bounds')
        summary['counts'].append(dict(nu=n,distinct_reports=cnt,lower=lower,upper=upper,
             bound_at_820085=next(v[key] for v in cap if v['seed']==820085),
             frequencies={str(v):f for v,f in sorted(Counter(q[key] for q in cap).items())}))
    def table(a):
        b=io.StringIO();w=csv.DictWriter(b,fieldnames=list(a[0]),lineterminator='\n');w.writeheader();w.writerows(a)
        return b.getvalue().encode()
    print('Archived boxes',len(cap),'oriented checks',len(sides),'corner matrices',len(cap)*64)
    print('Minimum-cardinality radius',float(two),'open root interval',float(lo),float(hi))
    print('Bracketed ratio',float(root['ratio_lower']),float(root['ratio_upper']))
    print('Cardinality bounds',[(float(q['nu']),q['lower'],q['upper']) for q in summary['counts']])
    return {'sides.csv':table(sides),'lengths.csv':table(cap),'algebra.json':(json.dumps(summary,indent=2,default=str)+'\n').encode()}
if __name__=='__main__':
    for name,raw in run().items():check((ROOT/name).read_bytes()==raw,name)
    print('Exact checks passed. No new experiments.')
