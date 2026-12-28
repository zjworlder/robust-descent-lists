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
wings()
