"""Reconstruct the nine pairs of witnesses in Table 2 from the report column."""
import sys,csv,json,zipfile
from collections import Counter
from fractions import Fraction as Q
from decimal import Decimal
from pathlib import Path
root=Path(__file__).resolve().parent
d=root/'work'/'boxes'
sys.path.insert(0,str(d))
import exact
v=exact.records()
z=zipfile.ZipFile(d/'previous.zip')
x=[json.loads(l,parse_float=Decimal)for l in z.read('base/sealed_predictions.jsonl').splitlines()]
centers={}
for k in ['820085','820170']:
 row=next(r for r in x if str(r['seed'])==k and r['error']==Decimal('0.030'))
 C=[[-y for y in rr]for rr in row['estimate']]
 print(k,C,row['A'])
 centers[k]=[[str(t)for t in rr]for rr in C]
 u,w,t,g,e=v[k]
 a,b= [tuple(map(Q,r)) for r in C]
 h=1 if k=='820085'else 2
 assert u==(a[h]-a[0])/2 and w==(b[0]-b[h])/2
 assert t==((b[0]+b[3-h])-(a[0]+a[3-h]))/(2*(u+w))
 assert g==(a[0]+a[3-h])/2+u*t-Q('.08')
print(centers)
assert centers==json.loads((root/'reference/key_inputs.json').read_bytes())
u,w,t,g,e=v['820085']
spec=json.loads((d/'certificates.json').read_text())['0.0165']['820085']
nu=Q('.0165');prev=None
tab=list(csv.DictReader((d/'nine.csv').open()))
for i,(r,_,_) in enumerate(spec['packing'],1):
 y=Q(r);l=y-nu;h=y+nu
 if i==1:a=b=(2*e,2*e,0,0)
 elif i==2:a=(-h/t,0,0,0);b=(-l,-l,0,0)
 elif i<=8:a=((e*(1+t)-h)/t,0,2*e,e);b=(0,0,0,l/(1-t))
 else:a=(0,0,2*e,(h-2*e*t)/(1-t));b=(0,0,l-e*(1-t),l+e*t)
 spec['packing'][i-1]=[r,a,b]
 lo,hi=-t,1-t
 for p in [a,b]:
  U,W,h,E1=exact.point(tuple(map(Q,p)),v['820085'])
  lo=max(lo,(-g-E1)/U,h/(U+W)-exact.D/U)
  hi=min(hi,(g+E1+h)/W,h/(U+W)+exact.D/W)
 print(i,float(lo),float(hi),float(lo-prev) if prev else 'first')
 assert prev is None or lo-prev>Q('0.00000224')
 assert (lo*10**7)//1==(Q(tab[i-1]['relaxed_low'])*10**7)//1
 assert (-hi*10**7)//1==(-Q(tab[i-1]['relaxed_high'])*10**7)//1
 prev=hi
stats=Counter()
exact.lower(v['820085'],nu,spec,stats)
exact.upper(v['820085'],nu,spec,stats)
print(stats)
assert stats=={'reports':9,'slabs':9,'points':354,'quadratics':10634}
print('PASS')
