"""Independent certificates by direct comparison, including unsampled directions.
Decimal arithmetic proposes new points only. Integer inequalities accept/reject each step.
"""
from pathlib import Path
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
import csv,sys,json,hashlib
from itertools import combinations
base=Path(__file__).resolve().parent
def require(ok,label):
    if not ok:raise ArithmeticError(label)
def law(name):
    def data(i,S):
        # Nonnegative displacement as numerator / denominator in state units.
        if name=='linear':return abs(i),2
        if name=='flat':return max(0,8*abs(i)-S)**2,128*S
        if name=='two':return (4*abs(i)-S)**2,32*S
        if name=='mixed' and i>=0:return i**4,2*S**3
        if name in ('mixed','p2','half2'):return i*i,2*S
        if name=='warp2':return (i*S+i*i)**2,S**3
        if name=='warp4':return (i*S+i*i)**4,S**7
        if name=='p3':return abs(i**3),2*S**2
        if name=='p4':return i**4,2*S**3
        if name=='p6':return i**6,2*S**5
        raise KeyError(name)
    def allowed(i,j,S,d):
        if name=='edge':
            if i<0:return (j-d)*S<=-i*i
            return j<=d or (j-d)**2<=i*S
        gap=j-i-d
        if gap<=0:return True
        if name=='p1.5':return 4*S*gap**2<=abs(i)**3
        n,q=data(i,S)
        return gap*q<=n
    def guess(i,S,d):
        if name=='edge':return d+(int(D(S*i).sqrt()) if i>=0 else -int(D(i*i)/S))
        if name=='p1.5':return i+d+int((D(abs(i)**3)/(4*S)).sqrt())
        n,q=data(i,S)
        return i+d+int(D(n)/q)
    return allowed,guess
def audit(row):
    name=row['model'];k=int(row['k']);n=int(row['directions'])
    with localcontext() as context:
        context.prec=3*k+59
        S=10**(2*k+41);d=10**(k+41)
        lo=0 if name.startswith(('half','warp')) else -S//2
        hi=S//2
        ok,guess=law(name)
        action=report=lo
        for j in range(1,n-1):
            a=guess(action,S,d)-3
            b=guess(report,S,d)+3
            require(action<a<hi and ok(action,a,S,d),'upper')
            require(report<b<hi and not ok(report,b,S,d),'separated reports')
            action,report=a,b
        require(ok(action,hi,S,d) and report<hi,'terminal')
        # Verify the penultimate positions in the other grid as well.
        S2=10**int(row['grid_power']);e=S2//10**k
        a=int(row['prev_upper_numerator']);b=int(row['prev_lower_numerator'])
        require(a<=b<S2//2 and ok(a,S2//2,S2,e),'second terminal')
        return n-1,n-2
def raw():
    # Reconstruct two-row matrices using a different path, verify all three
    # latent branches and the action window at every rational transition.
    delta=Q(1,50);ell=Q(1,100)
    total=0
    for flag in ['left','right','entire']:
        a,b={'left':(-Q(1,2),0),'right':(0,Q(1,2)),'entire':(-Q(1,2),Q(1,2))}[flag]
        for power in (1,2,3,4,6):
            def G(z):return abs(Q(z))**power/2
            h1=ell*b-2*delta;h2=ell*(a+G(a))+2*delta
            previous=None
            for group in [0,1,2]:
                for j in range(41):
                    t=Q(j,40);z=a+(b-a)*t
                    if group==0:h=ell*z-2*delta;u=Q(1,2)
                    if group==1:h=h1+t*(h2-h1);u=delta/(2*delta+ell*t*G(a))
                    if group==2:h=ell*(z+G(z))+2*delta;u=delta/(2*delta+ell*G(z))
                    w=1-u
                    M1=[Q(1,2)+u*(x-h) for x in [Q(1,2),-Q(1,2)]]
                    M2=[Q(1,2)-w*(x-h) for x in [Q(1,2),-Q(1,2)]]
                    require(min(M1+M2)>0 and (sum(M2)-sum(M1))/2==h,'Jacobian')
                    L=(Q(1,2)-delta-sum(M1)/2)/(M1[0]-M1[1])
                    R=(sum(M2)/2-Q(1,2)+delta)/(M2[1]-M2[0])
                    require(L<R and (group!=0 or R==ell*z) and (group!=2 or L==ell*z),'projection')
                    if previous is not None:
                        require(all(q>=p for q,p in zip([h,L,R],previous)),'monotone')
                    previous=h,L,R;total+=1
    return total
def exhaustive():
    # Finite-grid decision by exhaustive subsets versus directed reach.
    tests=0
    for n in range(2,10):
        for typ in ('linear','p1.5','edge','p2','warp2','two','flat','mixed'):
            S=120*(n-1)
            ix=[i*60 for i in range(n)] if typ=='warp2' else [i*120-S//2 for i in range(n)]
            ok,_=law(typ)
            for d in range(0,211,15):
                count=0
                for q in range(n-1):
                    for mid in combinations(ix[1:-1],q):
                        chain=[ix[0],*mid,ix[-1]]
                        if all(ok(i,j,S,d) for i,j in zip(chain,chain[1:])):
                            count=len(chain);break
                    if count:break
                j=0;greedy=1
                while j<n-1:
                    t=max(k for k in range(j,n) if ok(ix[j],ix[k],S,d))
                    if j==t:greedy=0;break
                    j=t;greedy+=1
                require(greedy==count,'finite exhaustive disagreement')
                tests+=1
    return tests
if __name__=='__main__':
    data=list(csv.DictReader((base/'counts.csv').read_text().splitlines()))
    require(len({(r['model'],r['k']) for r in data})==len(data)==76,'table')
    out=list(map(audit,data))
    print(json.dumps(dict(models=len(set(r['model'] for r in data)),cases=len(out),upper_steps=sum(a for a,b in out),lower_internal=sum(b for a,b in out),raw_checks=raw(),finite_grid=exhaustive()),sort_keys=True))
