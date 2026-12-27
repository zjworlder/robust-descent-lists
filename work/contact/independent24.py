"""Recheck by different coordinates, grids and constants. Only Decimal phase checks are diagnostic."""
from pathlib import Path
import csv,json,sys
from fractions import Fraction as Q
from math import isqrt
from decimal import Decimal as D,getcontext
getcontext().prec=60
H=Path(__file__).resolve().parent
def need(t,label):
    if not t:raise ArithmeticError(label)
def rows(f):return list(csv.DictReader((H/f).read_text(encoding="utf-8-sig").splitlines()))
def down(x):return x.numerator//x.denominator
def up(x):return -down(-x)
def wings():
    # In reflected coordinates t=v(b)-v(x). At fixed t, x=R_d(v(b)-t).
    # Equivalent to iterating w=-v(x), testing w <= -v(b).
    S=10**55;D=S//50;r=Q('.12');delta=Q('.02')
    g=json.loads((H/'wing_certificates.json').read_bytes())
    for tag,v in g.items():
        c,d=[1-2*Q(v[i]) for i in ['p','q']];K=(c+d)/2
        a=-r/2+delta/(d-r);b=r/2-delta/(c-r)
        def U(x,f):
            # enclosure of smaller root, rational radicand
            w=(f-2*x)**2-8*delta
            m=isqrt(down(w*S*S))
            return ((f+2*x-Q(m+1,S))/2,(f+2*x-Q(m,S))/2)
        sa=U(a,c);sb=U(b,c);vb=U(-b,d);va=U(-a,d)
        osc0=sb[0]-sa[1];osc1=sb[1]-sa[0]
        j=isqrt(down((K*K-8*delta)*S*S))
        m0=K-Q(j+1,S);m1=K-Q(j,S)
        need(a<(c-d)/4<b and d+2*a>Q('.8') and c-2*b>Q('.8'),'root')
        need(Q('.087')<m0<m1<Q('.089')<Q('.150')<osc0<osc1<Q('.152')<Q('.2'),'budgets')
        need(va[0]<=r<=va[1] and sb[0]<=r<=sb[1],'extreme')
        print(tag,'natural D,osc(a)',float(m0),float(osc0),'lifted D=1/5')
        for row in rows('bridges.csv'):
            if row['model']!=tag:continue
            nu=Q(row['parameter']);L=int(row['integer'])
            need(0<2*nu/K<m0,'error')
            # w=-v. Lower uses high x from low w, low d and low c. 
            # R_d(-w)=-w/2+delta/(d-w) decreases in w and d.
            for hi in [0,1]:
                w=down(r*S)
                f=up(d*S) if hi else down(d*S)
                k=up(c*S) if hi else down(c*S)
                shift=up(2*nu*S/K) if hi else down(2*nu*S/K)
                for n in range(1,L):
                    need(w>vb[1]*S,'premature arrival')
                    x=(2*D*S-w*(f-w))//(2*(f-w))+(1-hi)
                    need(f-w>4*S//5 and k-2*x>4*S//5,'monotonicity')
                    v=isqrt((k-2*x)**2-8*D*S)
                    w=(2*shift-k-2*x+v+hi)//2+hi
                need(w<=vb[0]*S,'late arrival')
    print('32 reflected lists')
def check_sadahiro():
    # H in Section 3.4, x0=1, terminal -1/2. Direct interval arithmetic on a decimal grid.
    S=10**48;expected=['-45.559','-55.330','-58.217','-58.966']
    P=10**30;pl=Q(3141592653589793238462643383279,P);ph=pl+Q(1,P)
    for n,exp in zip([16,64,256,1024],expected):
        def test(e,hi):
            x=S
            for _ in range(n):
                x=x*S//(S+x)+hi-e
                if 2*x<=-S:return True
            return False
        l=0;h=S
        while h-l>S//10**21:
            mid=(l+h)//2
            if test(mid,1):h=mid
            else:
                need(not test(mid,0),'precision')
                l=mid
        need(Q(exp)-Q('.0005')<n**3*Q(l,S)-n*ph**2<n**3*Q(h,S)-n*pl**2<Q(exp)+Q('.0005'),'S3.4')
    print('Section 3.4: four rounded values')
def atan(x):
    # Independent decimal approximation, diagnostic only.
    for _ in range(9):x=x/(1+(1+x*x).sqrt())
    return 512*sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(16))
def phase_test(eta):
    l=r=D('.5')
    def G(x):return x*x.sqrt()/2 if eta is None else x*x*(x*x/2+eta)
    def der(x):return D('.75')*x.sqrt() if eta is None else 2*x*(x*x+eta)
    def integral(x):
        if eta is None:return 4/x.sqrt()
        if not eta:return 2/(3*x**3)
        u=(2*eta).sqrt()
        return (1/x-atan(u/x)/u)/eta
    for i in range(12288):
        l=l-G(l);x=r
        for _ in range(5):x-=(x+G(x)-r)/(1+der(x))
        r=x
    return 24576-integral(l)-integral(r)-(G(l)/G(r)).ln()/2
def mixed():
    p={};S=10**51
    for row in rows('uniform.csv'):
        n=int(row['n']);t=row['eta'];eta=None if t=='None' else Q(t)
        if t not in p:p[t]=phase_test(None if eta is None else D(eta.numerator)/eta.denominator)
        need(D(row['phase_lo'])<p[t]<D(row['phase_hi']),'phase diagnostic')
        if row['model']=='moving':need(eta**3*n**2==1,'scaling')
        for key,j in [('e_lower',1),('e_upper',0)]:
            e=Q(row[key])*S;need(e.denominator==1,'step')
            # w=1/2-z runs downwards. Underestimate w for proving failure, overestimate it for success.
            w=S
            if eta is not None:v=down(eta*S);need(v==eta*S,'eta')
            for i in range(n):
                y=S-2*w
                g=isqrt(abs(y)**3//(32*S)) if eta is None else y*y*(y*y+8*S*v)//(32*S**3)
                w-=e.numerator+g+j
                if w<=0:break
            need((w>0 if j else w<=0 and i==n-1),'critical gap')
    print('16 interval decisions, 7 diagnostic phase values')
if __name__=='__main__':
    wings();check_sadahiro();mixed()
