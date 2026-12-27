"""Enumerate actions as cells and knots. Compare all subsets against one endpoint and a bit."""
from itertools import combinations,product
from collections import Counter
points=range(5) # even indices are knots, odd indices represent intervening open cells
allowed=[(i,j) for i in points for j in points if i<=j]
def check(t):
    if not t:raise ArithmeticError('endpoint test')
def solve(M,h,nu):
    # Sweep doubled endpoints and open cells to obtain compatible sets.
    cuts=sorted(set(2*x+e*2*nu for x in h for e in (-1,1)))
    reports=cuts+[(a+b)//2 for a,b in zip(cuts,cuts[1:])]
    fibers={tuple(i for i,t in enumerate(h) if abs(2*t-r)<=2*nu) for r in reports}-{()}
    actions=[set(range(a,b+1)) for a,b in M]
    common=[set.intersection(*(actions[i] for i in g)) for g in fibers]
    brute=next((k for k in range(1,6) if any(all(c.intersection(J) for c in common) for J in combinations(points,k))),None)
    if any(not v for v in common):return brute,None
    # Encode the initial interval as a knot and a membership bit, with no closure.
    def pack(S):
        j=max(S)
        check(S==set(range(j+1)))
        return (j+1)//2,j%2==0
    def unpack(k,closed):return range(2*k+int(closed))
    edges=[(i,j)for i,j in product(range(len(h)),repeat=2)if abs(h[i]-h[j])<=2*nu]
    def reaches(a,b):return not any(a<M[i][0] and b>M[j][1] for i,j in edges)
    state=pack({x for x in points if all(x<=b for a,b in M)})
    for step in range(1,6):
        ends=unpack(*state)
        if any(all(x>=a for a,b in M) for x in ends):return brute,step
        state=pack({b for b in points if any(a<=b and reaches(a,b) for a in ends)})
    return brute,None
def sweep(M,h,nu):
    # Action intervals are already ranks on the knot/cell partition.
    import heapq
    from collections import defaultdict
    starts,ends=defaultdict(list),defaultdict(list)
    for i,t in enumerate(h):
        starts[t-nu].append(i);ends[t+nu].append(i)
    left,right,windows=[],[],[]
    active=set()
    def get():
        if not active:return True
        for q in (left,right):
            while q[0][1] not in active:heapq.heappop(q)
        a,b=-left[0][0],right[0][0]
        if a>b:return False
        windows.append((b,a))
        return True
    for t in sorted(starts.keys()|ends.keys()):
        for i in starts[t]:
            active.add(i)
            heapq.heappush(left,(-M[i][0],i));heapq.heappush(right,(M[i][1],i))
        if not get():return None
        active.difference_update(ends[t])
        if not get():return None
    hits=[]
    for b,a in sorted(windows):
        if not hits or hits[-1]<a:hits.append(b)
    return len(hits)
out=Counter()
for h in [(0,1,2),(0,1,4)]:
    for nu in range(3):
        for M in product(allowed,repeat=3):
            a,b=solve(M,h,nu);check(a==b==sweep(M,h,nu));out[a]+=1
check(out=={1:8658,2:4410,3:336,None:6846})
print('Enumeration, endpoint and sweep',sum(out.values()),out)
