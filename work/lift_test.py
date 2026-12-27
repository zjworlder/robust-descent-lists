"""Rational unit tests of the inverse construction. No contact solver dependency."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
d=Q(1,50);s=Q(1,100);a=Q(1,2)
def need(q):
    if not q:raise ArithmeticError('lift')
def test(z,g):
    F=[x+y for x,y in zip(z,g)]
    lower=[(s*t-2*d,Q(0)) for t in z]
    upper=[(s*t+2*d,s*w)for t,w in zip(F,g)]
    knots=lower+upper
    data=[]
    for i in range(len(knots)*2-1):
        h,D=[(l+r)/2 for l,r in zip(knots[i//2],knots[(i+1)//2])]
        k=d/(2*d+D)
        M=((a+k*(a-h),a-k*(a+h)),(a-(1-k)*(a-h),a+(1-k)*(a+h)))
        def gain(x):
            p,q=[(a+x)*r+(a-x)*t for r,t in M]
            return min(p,q),q-p
        need(min(min(r) for r in M)>0 and gain(0)[1]==h and gain(h)==(a,0))
        lo=(a-d-sum(M[0])/2)/(M[0][0]-M[0][1])
        hi=(a-d-sum(M[1])/2)/(M[1][0]-M[1][1])
        need(lo<=hi and lo<=s*z[-1] and hi>=s*z[0])
        if data:need(data[-1][0]<lo and data[-1][1]<hi)
        data.append((lo,hi))
        for j,t in enumerate(z):
            need((gain(s*t)[0]>=a-d)==(lower[j][0]<=h<=upper[j][0]))
    need(data[0][1]==s*z[0] and data[-1][0]==s*z[-1])
    return len(data)*len(z)
stats=Counter()
for lengths in [(0,1,3,4),(0,2,3,4)]:
    z=[Q(i-2,4)for i in lengths]
    for g0 in product(range(9),repeat=4):
        if min(g0)>0:continue
        g=[Q(i,8)for i in g0]
        f=[x+y for x,y in zip(z,g)]
        if any(l>=r for l,r in zip(f,f[1:])):continue
        stats['checks']+=test(z,g);stats['families']+=1
        if g[0]==0:stats['left']+=1
        if g[-1]==0:stats['right']+=1
        if g0.count(0)>1:stats['multiple']+=1
        if max(g)==1:stats['unit']+=1
need(stats['families']==964 and stats['checks']==57840)
print(dict(stats))
