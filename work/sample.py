"""Exact finite comparison using realizable rows at nested report grids."""
from pathlib import Path
import sys,csv,heapq
from collections import defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parent))
from bench import x,focus,sub,inputs,Q,now
from locate import witness,flip
def scenarios(t,r,m):
    u,w,a,g,e=t;b=x.B
    rows=set()
    for i in range(m+1):
        y=(b+r)*Q(2*i-m,m)
        for rev in (False,True):
            _,row=witness(flip(t) if rev else t,min(b,r+(-y if rev else y)))
            row=tuple(row[::-1] if rev else row)
            k,l,p,q=row
            x.check(0<=min(row)<=max(row)<=b and max(abs(k-l),abs(p-q))<=e,'row')
            rows.add(row)
    for row in sorted(rows):
        U,W,h,G=x.point(row,t)
        # rank: 0 knot, 1 just to its right, -1 just to its left
        L=max(((-g-G)/U,1), (h/(U+W)-x.D/U,0),(-a,0))
        H=min(((g+G+h)/W,-1),(h/(U+W)+x.D/W,0),(1-a,0))
        yield h,L,H
def sweep(mat,r):
    starts=defaultdict(list);ends=defaultdict(list)
    for i,(h,l,b) in enumerate(mat):
        starts[h-r].append(i);ends[h+r].append(i)
    active=set();L=[];H=[];fibers=[]
    def get():
        if not active:return
        for q in (L,H):
            while q[0][-1] not in active:heapq.heappop(q)
        lower=(-L[0][0],-L[0][1]);upper=H[0][:2]
        x.check(lower<=upper,'empty')
        fibers.append((upper,lower))
    for y in sorted(starts.keys()|ends.keys()):
        for i in starts[y]:
            active.add(i)
            h,(l,a),(b,c)=mat[i]
            heapq.heappush(L,(-l,-a,i));heapq.heappush(H,(b,c,i))
        get();active.difference_update(ends[y]);get()
    # Adjacent ranks at distinct real knots represent the same intervening cell.
    # Comparing a right-open end to a left-open start needs only the real ordering.
    hits=[]
    for b,l in sorted(fibers):
        if not hits or hits[-1]<l:hits.append(b)
    return len(hits)
def run(out):
    data=inputs();rows=[]
    for k in focus:
        for n in sub:
            t=data[k][0];r=Q(n);prev=0
            for m in (16,64,256,1024):
                a=now();mat=list(scenarios(t,r,m));b=now();z=sweep(mat,r);c=now()
                x.check(z>=prev,'nested');prev=z
                rows.append([k,n,m+1,len(mat),z,b-a,c-b])
            print(k,n,[p[4] for p in rows[-4:]],flush=True)
    out.mkdir(exist_ok=True,parents=True)
    with (out/'sample.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('seed radius knots matrices lower generate_ns sweep_ns'.split());w.writerows(rows)
if __name__=='__main__':run(Path(sys.argv[1]))
