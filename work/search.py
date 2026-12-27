"""Matched strict root searches. No use of threshold data until the last comparison."""
from pathlib import Path
import sys,csv
from fractions import Fraction as F
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder))
from decision import a,check,inv
Z=10**22
def find(n,eta,start):
    stats=[0,0]
    def hit(k):
        check(0<=k<=Z)
        stats[0]+=1
        lo=hi=-a.S//2
        step=k*(a.S//Z)
        for _ in range(n):
            stats[1]+=1
            lo+=step+a.inc(lo,eta);hi+=step+a.inc(hi,eta)+1
            if lo>=a.S//2:return True
            check(hi<a.S//2)
        return False
    if start is None:
        L=0;R=Z
    else:
        m=int(start*Z);step=max(1,m//(n*n))
        if hit(m):
            R=m
            while True:
                L=max(0,m-step)
                if not hit(L):break
                R=L;step*=2
        else:
            L=m
            while True:
                R=min(Z,m+step)
                if hit(R):break
                L=R;step*=2
    while R-L>1:
        k=(R+L)//2
        if hit(k):R=k
        else:L=k
    return (F(L,Z),F(R,Z)),stats
def run(out):
    sols={};res=[]
    for row in csv.DictReader((folder/'contact/uniform.csv').read_text().splitlines()):
        tag=row['model'];n=int(row['n']);eta=None if tag=='p1.5' else F(row['eta'])
        pred=[None]+[sum(inv(n,eta,*ph))/2 for ph in [(0,0),(F(row['phase_lo']),F(row['phase_hi']))]]
        vals=[]
        for v in pred:
            s,t=find(n,eta,v);vals.extend(t)
            if (tag,n) in sols:check(s==sols[tag,n])
            sols[tag,n]=s
        res.append([tag,n,*vals])
    for r in csv.DictReader((folder/'contact/uniform.csv').read_text().splitlines()):
        check(sols[r['model'],int(r['n'])]==(F(r['e_lower']),F(r['e_upper'])))
    with (out/'search.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('model n cold_calls cold_pairs integral_calls integral_pairs phase_calls phase_pairs'.split());w.writerows(res)
    print([sum(z[k] for z in res)for k in range(2,8)],sum(z[6]<z[4] for z in res))
if __name__=='__main__':run(Path(sys.argv[1]))
