"""Cross-check the critical gaps with direct integer majorants. Finite, non-asymptotic
bound tested on degree 2, 4, 6. Additional Decimal check of phase subsums (diagnostic)."""
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
import csv,math,json
H=Path(__file__).resolve().parent
def rows(n):return list(csv.DictReader((H/n).read_text().splitlines()))
def need(c,msg):
    if not c:raise ArithmeticError(msg)
def side(m,p):
    q=Q(p,2)*m**(p-1)
    return q/8+Q(7,12)/(1-q)*((1+q)*p*q/(p-1)+2*q*q)
def phase_diagnostic(p,lower,upper):
    with localcontext() as ctx:
        ctx.prec=48
        def R(y):
            return ((1+y)**(1-p)-1)/((1-p)*y)+(1+y).ln()*p/2-1
        t=v=D('.5');total=-D(2)**(p+1)/(p-1)
        for _ in range(2048):
            z=v
            for j in range(7):
                z-=(z+z**p/2-v)/(1+p*z**(p-1)/2)
            v=z
            total-=R(-t**(p-1)/2)+R(v**(p-1)/2)
            t-=t**p/2
        error=side(Q(t),p)+side(Q(v),p)
        need(Q(total)-error<lower<upper<Q(total)+error,'partial series')
def terminal(a,p,n,right):
    # Opposite enclosure for the two thresholds, at another scale.
    S=10**50;M=2*S**(p-1);i=-S//2
    D0=S*a
    need(D0.denominator==1,'decimal')
    for _ in range(n):
        if i>=S//2:return True
        i+=D0.numerator+(i**p+int(right)*(M-1))//M
    return i>=S//2
def main():
    for u in rows('phase.csv'):
        p=int(u['p']);phase_diagnostic(p,Q(u['phi_lower']),Q(u['phi_upper']))
    a=rows('thresholds.csv')
    for z in a:
        p,n=int(z['p']),int(z['n_gaps']);l,h=Q(z['d_lower']),Q(z['d_upper'])
        need(h-l==Q(1,10**18) and not terminal(l,p,n,True) and terminal(h,p,n,False),'cutoff')
    k=0
    for z in rows('counts.csv'):
        if z['model'] not in ('p2','p4','p6'):continue
        p=int(z['model'][1]);e=Q(1,10**int(z['k']));m=Q(1,2);q=p*m**p
        J=-Q(2**(p+1),p-1)
        # The omitted infinite tail after subtracting its constant term is positive.
        err=8*e*m**(1-2*p)/(2*p-1)
        B=2*side(m,p)+1/(1-q)+q/(2*(1-q))
        # This comparison is diagnostic (real constants evaluated in binary64).
        V=2*math.pi/(p*math.sin(math.pi/p))*2**(1/p)*float(e)**(1/p-1)+float(J)
        diff=int(z['directions'])-1-V
        need(-B<diff<B+err,'finite remainder')
        k+=1
    print(json.dumps(dict(phase_partial_sums=3,threshold_brackets=len(a),finite_comparisons=k)))
if __name__=='__main__':main()
