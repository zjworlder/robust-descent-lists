"""Direct bridges to the archived T9 and T12. Certified state enclosures.
For T9 the count is a LOCAL passage time. T12 counts are global minimum list lengths.
"""
import json,csv,sys,io
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, log, pi, sqrt
base=Path(__file__).resolve().parent
def check(t,l):
    if not t:raise ArithmeticError(l)
def write(f,s):
    p=base/f
    if '--write' in sys.argv and not (base/'SHA256SUMS.txt').exists():p.write_bytes(s.encode())
    check(p.read_bytes()==s.encode(),f)
def down(f,scale):return f.numerator*scale//f.denominator
def up(f,scale):return -down(-f,scale)
def ninth():
    row,=[v for v in csv.DictReader((base/'sides.csv').read_text().splitlines()) if v['seed']=='820085' and v['side']=='+']
    u,w,theta,gamma,E,r,x0=[F(row[k]) for k in ['u','w','theta','gamma','eta','r','x0']]
    delta=F('0.02');W=w-E;C=2*E+theta*u-(1-theta)*E;cut=F(1,100000)
    check(x0==gamma/w and E==F('.03') and r>x0,'source')
    # Direct inversion of F_x(U,W)=T(U,W). Larger root varies along J^{-1}.
    S=10**110
    def root(x):
        a=x+theta;b=W*x+delta-C;c=delta*W
        disc=b*b-4*a*c
        q=isqrt(down(disc,S*S))
        l=(-b+F(q,S))/(2*a);h=(-b+F(q+1,S))/(2*a)
        check(u<l<h<u+E and 2*a*l+b>0 and (a*l+b)*l+c<=0<(a*h+b)*h+c,'branch')
        return l,h
    L,H=root(x0)
    Nl,Nh=(C-theta*H)/2,(C-theta*L)/2
    check(F('.01652470598255')<Nl<Nh<F('.016524705982555'),'critical')
    def A(t):return (1-x0/(1-theta))*t/(w+t/(1-theta))
    # Ratio lies between these endpoints by interval enclosure.
    rl=(1-x0/(1-theta))/w*theta*(L+W)/(theta-delta*W/H**2+x0)
    rh=(1-x0/(1-theta))/w*theta*(H+W)/(theta-delta*W/L**2+x0)
    check(F('2.53100965')<rl<rh<F('2.53100966'),'T9 ratio')
    # Bounds over the local interval used in the manuscript.
    m,z=root(x0+A(cut))
    amin=delta*W/H**2-x0-A(cut);amax=delta*W/m**2-x0
    check(0<amin<amax<theta and theta*(x0+delta/(u+E))>amax*(1-theta),'support')
    check(x0+A(cut)<r and theta*(H-m)<F('.0001'),'cut')
    def next_step(i,side):
        l,h=root(x0+A(F(i,S)))
        return down(theta*(L-h),S) if side<0 else up(theta*(H-l),S)
    for k in [6,8,10,12,16,20,30,40,60,80]:
        d=S//10**k;i=j=0;n=0
        while j<cut*S:
            l,h=next_step(i,-1)+d,next_step(j,1)+d
            check(i<l<=h and j<h and n<265,'reach')
            i,j=l,h;n+=1
        check(i>=cut*S,'T9 ambiguous exit')
        yield ['T9_local',k,'2(N-nu)=10^-k',n,(k-5)*log(10)/log(float(rl))]
def twelfth():
    geo=json.loads((base/'wing_certificates.json').read_bytes())
    previous=list(csv.DictReader((base/'critical.csv').read_text().splitlines()))
    S=10**42; r=12*S//100;D=S//50
    for group,val in geo.items():
        c,d=[1-2*F(val[k]) for k in ['p','q']];K=(c+d)/2
        b=F('.06')-F('.02')/(c-F('.12'));a=F('-.06')+F('.02')/(d-F('.12'))
        x0=(c-d)/4;check(a<x0<b,'interior')
        # Instead of iterating v, propagate x directly. Use 42 digit outward endpoints.
        cl,ch=down(c,S),up(c,S);dl,dh=down(d,S),up(d,S)
        def inv(x,p,sign):
            z=(p-2*x)**2-8*D*S;w=isqrt(z)
            return (p+2*x-w+sign)//2
        def R(t,p,sign):
            check(-r-100<t<r+100 and p+t>0,'R range')
            return (t*(p+t)+2*D*S)//(2*(p+t))+sign
        sig=sqrt(float(K*K-F('.16')))
        lead=pi*(1+float(K)/sig)*sqrt(float(K)*sig**3/.64)
        e=K*K-F('.16');z=isqrt(down(e,S*S))
        nl=K*(K-F(z+1,S))/2;nh=K*(K-F(z,S))/2
        pts=[(F(t['nu']),int(t['direction_count'])) for t in previous if t['pair']==group]
        pts.extend((F(down(nl,10**24),10**24)-F(1,10**k),0) for k in [7,8])
        for n,(nu,truth) in enumerate(pts,1):
            check(0<nu<nl,'radius')
            l,h=down(a,S),up(a,S)
            shiftL,shiftH=down(2*nu/K,S),up(2*nu/K,S)
            count=1
            while h<b*S:
                t=inv(l,ch,-1)-shiftH
                t2=inv(h,cl,1)-shiftL
                ll,hh=R(t,dh,0),R(t2,dl,1)
                check(l<ll<=hh and h<hh and count<90000,'T12 advance')
                l,h=ll,hh;count+=1
            check(l>=b*S and (not truth or count==truth),'T12 exit')
            check(nh-nl<F(1,10**39),'bracket')
            yield [group,n,str(nu),count,lead/sqrt(float((nl+nh)/2-nu))]
def main():
    h=io.StringIO();out=csv.writer(h,lineterminator='\n')
    out.writerow(['model','index_or_k','parameter','integer','leading','observed_difference'])
    rr=list(ninth())+list(twelfth())
    for model,k,p,n,s in rr:out.writerow([model,k,p,n,f'{s:.9f}',f'{n-s:.9f}'])
    write('bridges.csv',h.getvalue())
    print('T9 local', [r[3] for r in rr[:10]],'T12 global',len(rr)-10,'largest',max(r[3]for r in rr))
if __name__=='__main__':main()
