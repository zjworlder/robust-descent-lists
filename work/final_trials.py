"""Budget proof, matched baselines and separately timed phase preparation. Python 3.12."""
from pathlib import Path
from time import perf_counter_ns as clock
import csv,sys
from fractions import Fraction as Q
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from search import a,find,inv,Z,check
def rows(name):return list(csv.DictReader((root/name).read_text().splitlines()))
def save(path,head,items):
    with path.open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(items)
def floor(z):return z.numerator//z.denominator
def limits(n,eta):
    d=Q(8) if eta is None else Q(101,24)
    g=Q(1,6) if eta is None else Q(1,32)+eta/4
    t,u=a.itail(Q(1,2),eta)
    return n+2*t/(1+1/(n*g)),n+d+2*u
def start(tag,n,eta,ph):
    if tag=='length':return (0,(Z+n-1)//n)
    if tag=='convex':
        m,M=limits(n,eta)
        lo,hi=inv(n,eta,n-M,n-m)
        return max(0,floor(lo*Z)-1),min((Z+n-1)//n,-floor(-hi*Z))
    if tag=='phase':return sum(inv(n,eta,*ph))/2
    return None
def bisect(n,eta,tag,initial):
    if tag in ('unit','phase'):return find(n,eta,initial)
    l,h=initial;check(0<=l<h<=Z)
    calls=pairs=0
    while h-l>1:
        m=(l+h)//2;calls+=1;d=m*(a.S//Z)
        lo=hi=-a.S//2
        for j in range(n):
            pairs+=1
            lo+=d+a.inc(lo,eta);hi+=d+a.inc(hi,eta)+1
            if 2*lo>=a.S:h=m;break
            check(2*hi<a.S)
        else:l=m
    return (Q(l,Z),Q(h,Z)),(calls,pairs)
def trial(out):
    out.mkdir(parents=True,exist_ok=True)
    model=['p1.5','pure4','positive','moving']
    paths=[(key,n,None if key=='p1.5' else Q(0) if key=='pure4' else Q(1,4) if key=='positive' else Q(1,2**(4+2*j))) for key in model for j,n in enumerate([64,512,4096,32768])]
    cache={};tim=[];logs=[];sol={}
    for eta in dict.fromkeys(r[2] for r in paths):
        t=clock();v,w=a.phase(eta,8192);cost=clock()-t
        cache[eta]=tuple(map(Q,a.pair(v,w)))
        tim.append([str(eta),*map(str,cache[eta]),cost])
    tags=['unit','length','convex','phase']
    for j,(k,n,eta) in enumerate(paths):
        shift=(j+j//4)%4
        for tag in tags[shift:]+tags[:shift]:
            t=clock();v=start(tag,n,eta,cache[eta]);u=clock()
            result,(calls,pairs)=bisect(n,eta,tag,v);r=clock()
            if (k,n) in sol:check(sol[k,n]==result)
            sol[k,n]=result
            logs.append([k,n,tag,calls,pairs,u-t,r-u])
    # Historical inputs inspected only after solving.
    tests=[]
    for row in rows('contact/uniform.csv'):
        k=row['model'];n=int(row['n']);eta=None if k=='p1.5' else Q(row['eta'])
        l,h=sol[k,n]
        check((l,h)==(Q(row['e_lower']),Q(row['e_upper'])))
        check(cache[eta]==(Q(row['phase_lo']),Q(row['phase_hi'])))
        b,c=limits(n,eta)
        check(b<=a.integral(h,eta)[0] and a.integral(l,eta)[1]<=c)
        for trial in rows('measured/decisions.csv'):
            if (trial['model'],int(trial['n']))!=(k,n):continue
            e=Q(trial['slack']);low,high=a.integral(e,eta)
            z='Y' if high<=b else 'N' if low>c else '?'
            check(z=='?' or z==trial['truth'])
            check(trial['guard']=='?' or trial['guard']==z)
            tests.append([k,n,trial['signed_bp'],trial['truth'],trial['guard'],z])
    check(len(tests)==128)
    save(out/'phase_setup.csv','eta low high ns',tim)
    save(out/'matched.csv','model n method calls pairs setup_ns orbit_ns',logs)
    save(out/'convex.csv','model n signed_bp truth old new',tests)
    print('preparation ns',sum(t[-1]for t in tim))
    for tag in tags:
        print(tag,[sum(r[j] for r in logs if r[2]==tag)for j in range(3,7)])
    from collections import Counter
    print(Counter((r[1],r[-1]) for r in tests),Counter(r[-1] for r in tests))
if __name__=='__main__':trial(Path(sys.argv[1]))
