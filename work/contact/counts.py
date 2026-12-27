"""Directed integer-grid upper covers and strict lower packings, in a two-row simplex.
Re-run with Python >=3.11. No packages, network or solver required.
"""
from math import isqrt,pi,sin,log,sqrt
from pathlib import Path
from fractions import Fraction as Q
import sys,csv,io,hashlib
base=Path(__file__).resolve().parent
def demand(z,*why):
    if not z:raise ValueError(why)
def commit(name,data):
    p=base/name
    if '--write' in sys.argv and not (base/'SHA256SUMS.txt').exists():
        p.write_bytes(data.encode())
    demand(p.read_bytes()==data.encode(),'repeat',name)
def targets():
    for name in ('linear','p1.5','p2','p3','p4','p6','half2','warp2','warp4','mixed','two','flat','edge'):
        ks=[2,3,4,5,6]
        if name in ['linear','p1.5']:ks+=[8] if name=='p1.5' else [10,20,40,80]
        if name=='edge':ks+=[10,20,40,80,160,320]
        for k in ks:yield name,k
def ends(name,S):
    a=0 if name in ['half2','warp2','warp4'] else -S//2
    return a,S//2
def floor_map(name,S):
    if name=='linear':return lambda t:t+abs(t)//2
    if name=='p1.5':return lambda t:t+isqrt(abs(t)**3//(4*S))
    if name=='edge':return lambda t: -( (t*t+S-1)//S) if t<0 else isqrt(t*S)
    if name=='two':return lambda t:t+(abs(t)-S//4)**2//(2*S)
    if name=='flat':return lambda t:t+max(0,abs(t)-S//8)**2//(2*S)
    if name=='mixed':return lambda t:t+(t*t//(2*S) if t<0 else t**4//(2*S**3))
    if name in ['warp2','warp4']:
        p=int(name[-1]);den=S**(2*p-1)
        # G=.5^0 * (z+z^2)^p. G <= 9/16 on [0,1/2].
        return lambda t:t+(t*(t+S))**p//den
    p=2 if name=='half2' else int(name[-1])
    den=2*S**(p-1)
    return lambda t:t+abs(t)**p//den
def certify(name,k,pad=26):
    # t is a signed integer, z=t/S. d=10^(-k) and nu=.04-.005*d.
    S=10**(2*k+pad);a,b=ends(name,S);d=S//10**k
    f=floor_map(name,S)
    # The upper list starts at a and ends at b. Each next action is rounded down.
    # The lower reports start at the extreme left. Every internal report r is
    # strictly greater than F(previous)+d. The last report forces b.
    u=l=a;steps=0
    while u<b:
        new=f(u)+d
        demand(u<new,name,k,'advance')
        steps+=1
        if new>=b:
            demand(f(l)+d>=b,name,k,'first arrival')
            break
        nxt=f(l)+d+1
        demand(new<=nxt<b,name,k,'inconclusive grids')
        u,l=new,nxt
    # The penultimate report lies left of b but excludes use of b.
    # Otherwise the lower sequence would not certify the full count.
    return steps+1,u,l,S
def terms(name,k):
    t=10.**k if k<300 else None
    def A(p,c=.5):
        return pi/(p*sin(pi/p))*c**(-1/p)*t**(1-1/p)
    L=k*log(10)
    if name=='linear':return L*(1/log(2)+1/log(1.5)),0
    if name=='edge':return 2*log(L)/log(2),0
    if name=='two':return 4*A(2),0
    if name=='flat':return .25*t,2*A(2)
    if name=='mixed':return A(4),A(2)
    if name=='half2':return A(2),.5*L
    if name=='warp2':return A(2,1),-.5*L
    if name=='warp4':return A(4,1),-pi/2*sqrt(t)+6*pi/(4*sin(3*pi/4))*t**.25-4.5*L
    return 2*A(float(name[1:])),0
def build():
    h=io.StringIO();out=csv.writer(h,lineterminator='\n')
    out.writerow(['model','k','directions','leading','next_terms','L_minus_leading','L_minus_expansion','grid_power','prev_upper_numerator','prev_lower_numerator'])
    for name,k in targets():
        n,u,l,S=certify(name,k)
        a,b=terms(name,k)
        out.writerow([name,k,n,*[f'{z:.9f}' for z in [a,b,n-a,n-a-b]],len(str(S))-1,u,l])
    commit('counts.csv',h.getvalue())
    print('Matched cover and separated lower reports',len(h.getvalue().splitlines())-1)
if __name__=='__main__':build()
