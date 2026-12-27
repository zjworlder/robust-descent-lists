"""Second verification of the algebra and report intervals. Uses no functions from certificate.py.
Only existing matrices, rational inequalities, and lengths of scalar intervals are read.
"""
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal,localcontext
from collections import Counter
import csv,io,json,zipfile
root=Path(__file__).resolve().parent
def test(q,n):
    if not q:raise ValueError(n)
def table(n):return list(csv.DictReader((root/n).read_text(encoding='utf-8-sig').splitlines()))
with zipfile.ZipFile(root/'previous.zip') as old:
    def csvread(name):return list(csv.DictReader(old.read(name).decode('utf-8-sig').splitlines()))
    menu=csvread('menu_certificates.csv')
    raw=[json.loads(s,parse_float=Q) for s in old.read('base/sealed_predictions.jsonl').decode().splitlines()]
    faces=json.loads(old.read('支撑面/face_bounds.json'))['rows']
    names=[q['seed'] for q in csvread('base/commitment.csv') if q['policy']=='adjust']
grp={int(q['seed']):q for q in menu};sizes=table('lengths.csv')
test(len(names)==len(grp)==len(faces)==82 and names==[r['seed'] for r in sizes],'sample')
e=Q(3,100);d=Q(1,50);tau=Q(1,20)
def dot(r,x):return sum(a*b for a,b in zip(r,x,strict=True))
def point(a,b,t):return tuple(x*t+y*(1-t) for x,y in zip(a,b))
def at(seed):
    q=grp[seed];v=raw[int(q['i'])]
    f=next(x for x in faces if x['seed']==seed)
    ab=[tuple(map(Q,f[item])) for item in ('z1','z2')]
    A,B=[tuple(-a for a in row) for row in v['estimate']]
    z,y=ab
    u=dot(A,z)-dot(A,y);w=dot(B,y)-dot(B,z);t=(dot(B,y)-dot(A,y))/(u+w)
    return A,B,z,y,t,u,w
def add(M,j,h):return tuple(v+(h if i==j else 0) for i,v in enumerate(M))
def low(row):return tuple(x-e for x in row)
def observe(row1,row2,z,y,t):
    m=point(z,y,t)
    return dot(row2,m)-dot(row1,m),dot(row1,z)-dot(row1,y),dot(row2,y)-dot(row2,z)
A,B,z,y,t,u,w=at(820170)
r=Q(grp[820170]['right_shift']);l=Q(grp[820170]['left_shift'])
a=Q(grp[820170]['right_after']);b=Q(grp[820170]['left_before'])
AQ=low(A);BQ=low(B)
left=add(BQ,0,2*a/(1-t))
test(observe(AQ,left,z,y,t)[0]==a and dot(left,point(z,y,t+r))==tau,'gain equality')
f=add(AQ,2,2*e);g=add(add(BQ,2,2*e),1,2*b)
hh,U,W=observe(f,g,z,y,t)
test((hh,U,W)==(b,u+e,w-e) and dot(f,point(z,y,t+hh/(U+W)))-dot(f,point(z,y,t-l))==d,'regret equality')
radius=(b-a)/2
test(all((int(r['seed'])==820170 or Q(r['strict_radius'])>radius) for r in menu),'minimum cardinality')
test(all(max(abs(a-b) for a,b in zip(row,nominal))<=e for row,nominal in ((left,B),(f,A),(g,B))),'membership')
A,B,z,y,t,u,w=at(820085);V=w-e
x=(dot(low(B),point(z,y,t))-tau)/w
test(dot(low(B),point(z,y,t+x))==tau,'low row exact')
def dec(a):return Decimal(a.numerator)/Decimal(a.denominator)
with localcontext() as c:
    c.prec=78
    # Direct formula for the larger root, independently of the sign bracket.
    a=t+x; b=2*e+t*u-(1-t)*e-V*x-d; cc=d*V
    U=(dec(b)+dec(b*b-4*a*cc).sqrt())/(2*dec(a))
    n=(U+dec(V))*(dec(x)+dec(d)/U)/2
    test(Decimal('0.01652470598255')<n<Decimal('0.016524705982555'),'root')
    print('Independent quadratic reading',str(n)[:35])
    residual=1/(U+dec(V))+2*n/(dec(t)*(U+dec(V))**2)-dec(d)/(dec(t)*U**2)
    ratio=dec((1-x/(1-t))/w)/residual
    test(Decimal('2.53100965')<ratio<Decimal('2.53100966'),'ratio')
    print('Derivative ratio',str(ratio)[:29])
L=Q('0.01652470598255');R=Q('0.016524705982555')
diag=[]
for n in (L,R):
    uu=u+(2*e-(1-t)*e-2*n)/t
    first=add(low(A),1,2*(uu-u));second=add(add(low(B),1,2*e),2,2*e)
    test(all(abs(val-ref)<=e for row,base in ((first,A),(second,B)) for val,ref in zip(row,base)),'membership')
    h,p,q=observe(first,second,z,y,t)
    test((h,p,q)==(2*n,uu,V),'contrast at bracket')
    diag.append(dot(first,point(z,y,t+h/(p+q)))-dot(first,point(z,y,t+x))-d)
    # Verify that the two-row mixture is supported at the threshold on all vertices
    # using directly listed vertices of the clipped octahedron for A=(1,1,-1).
    vertices=[(0,0,0),(-1,0,0),(0,-1,0),(0,0,1),(Q(1,2),-Q(1,2),0),(-Q(1,2),Q(1,2),0),
              z,y,(-Q(1,2),0,-Q(1,2)),(0,-Q(1,2),-Q(1,2))]
    score=lambda v:w*dot(first,v)+uu*dot(low(B),v)
    test(max(map(score,vertices))==score(z)==score(y)==score(point(z,y,t+x)),'mixed support')
test(diag[0]<0<diag[1],'dual boundary')
print('Endpoint gain, loss and mixed support inequalities checked')
# Derive the small-list cutoffs afresh and check which equality is attained.
for seed,entry in grp.items():
    A,B,z,y,t,u,w=at(seed)
    eta=e*sum(abs(a-b) for a,b in zip(z,y))
    gm=dot(low(B),point(z,y,t))-tau
    def cutoff(u,w,t):
        r=2*e/(u+w)-d/u
        if w*r>=gm:return (w*r-gm)/(1-r/(1-t))
        return -(d-(w+eta)*r)*(u+w)/(w+eta)
    right=cutoff(u,w,t);left=-cutoff(w,u,1-t)
    checkradius=(left-right)/2 if right<left else min(left+d*(u+w)/(w+eta),d*(u+w)/(u+eta)-right)/2
    test((right,left,checkradius)==tuple(Q(entry[k]) for k in ['right_after','left_before','strict_radius']),('short list',seed))
    test(checkradius>radius or (checkradius==radius and seed==820170 and gm>u*Q(entry['left_shift'])),seed)
print('All 82 small-list cutoff pairs and the limiting tie checked')
out=json.loads((root/'algebra.json').read_text(encoding='utf-8'))
oriented={(int(r['seed']),r['side']):r for r in table('sides.csv')}
test(len(oriented)==164,'orientation count')
num=0
for col in out['counts']:
    nu=Q(col['nu']);costs=[]
    for record in sizes:
        key=int(record['seed']);A,B,z,y,t,u,w=at(key);x=point(z,y,t)
        gamma=dot(A,x)-tau-e
        eta=e*sum(abs(i-j) for i,j in zip(z,y))
        n=1
        for label,uu,ww,theta in [('+',u,w,t),('-',w,u,1-t)]:
            side=oriented[key,label]
            radius=2*e/(u+w)-d/uu
            xc=min(radius,gamma/ww)
            ceiling=d*(u+w)/(uu+eta)
            width=u+w-2*eta
            beta=ww/(1-radius/(1-theta))
            H=2*L if (key,label)==(820085,'+') else ceiling+width*xc
            test([Q(side[k]) for k in ('r','x0','H','h0','dmin','b')]==[radius,xc,H,ceiling,width,beta],'independent parameters')
            test(ceiling>nu and H>2*nu and width>beta and (ww+eta)*radius+(ww+eta)/(u+w)*max(0,2*nu-ceiling)<d,'tails')
            if radius==xc:
                test(gamma>ww*xc,'uniform strict gain');n+=1;continue
            if ceiling<2*nu:
                # Test the analytic margin for the inner response with a conservative slope.
                scale=2*(u+w+2*eta)
                decrease=min(xc/2,(H-2*nu)/(2*scale))
                test(xc>decrease>0 and H-scale*decrease>2*nu,'inner interval')
                n+=1
            # Follow successive right endpoints directly in report units.
            a=Q(0)
            while True:
                n+=1;num+=1
                p=a/beta
                if p>=radius-xc:break
                end=H-2*nu+width*p
                test(end>a and n<100 and gamma-ww*(xc+p)+(1-radius/(1-theta))*a>=0,'endpoint or coverage')
                a=end
        test(n==int(record[str(float(nu))]),('list length',key,nu,n))
        costs.append(n)
    test(max(costs)==col['upper'] and Counter(map(str,costs))==col['frequencies'],'histogram')
    # Verify all incompatible pairs, with algebraic endpoints enclosed between rationals.
    delta=2*(R-nu)
    starts=[delta*(3**j-1)/2 for j in range(col['distinct_reports']+1)]
    test(starts[-2]<=Q('0.01')<starts[-1],'count')
    _,_,_,_,t,u,w=at(820085)
    for j,v in enumerate(starts[:-1]):
        for r in starts[:j]:
            test(v-delta>=3*r and v<=Q('0.01') and v>=delta,'separation')
    test(max(3,len(starts)-1)==col['lower'],'lower')
print('All 328 box and radius combinations, including',num,'progression intervals, passed.')
