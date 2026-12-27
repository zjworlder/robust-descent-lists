import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cert import *
from verify import rows,cs
import collections
obs=rows('passage.csv');ste=rows('limits.csv')
assert len(obs)==44 and len(ste)==40
for i in (1,2):
 c,d=pair(i);K=(c+d)/2
 for box in (0,1):
  a=[v for v in obs if v['pair']==str(i) and v['model']==str(box)]
  sub=[v for v in ste if v['pair']==str(i) and v['model']==str(box)]
  assert [int(x['K'])for x in sub]==list(range(3,13))
  assert all(F(x['hi'])<F(y['lo'])for x,y in zip(sub,sub[1:]))
  assert F(sub[box]['hi'])<F('.0165')<F(sub[box+1]['lo'])
  if box==0:
   old=[r for r in rows('work/geometry/critical.csv') if r['pair']==f'{i}_station']
   for x in old:assert any(F(y['nu'])==F(x['nu'])and y['K']==x['direction_count']for y in a)
  t=cs[f'{i}{box}'];u=F(t['nu']);v=u+F('1e-18');L,H=2*u/K,2*v/K
  assert down(u,16)==down(v,16)
  if box:
   l=F(t['z'])-F('1e-17');h=l+F('2.1e-17')
   tl,th=l+L,h+H
   pp=A/(A+th)**3+2*d0*(1-c)**2/(c*A-(1-c)*tl)**3+B/(B-l)**3+2*d0*(1-d)**2/(d*B+(1-d)*h)**3
   qq=A/(A+tl)**3+2*d0*(1-c)**2/(c*A-(1-c)*th)**3+B/(B-h)**3+2*d0*(1-d)**2/(d*B+(1-d)*l)**3
   bl=pp/(2*values(c,d,tl,l)[2]);bh=qq/(2*values(c,d,th,h)[2])
   assert F(t['beta'])<bl<bh<F(t['beta'])+F('1e-12')
   assert F(t['coef'])<piL*root(K/(2*bh))[0]<piH*root(K/(2*bl))[1]<F(t['coef'])+F('1e-12')
  for z in a:
   if z['input'][0]!='k':continue
   q=F(z['nu']);n=int(z['K'])
   assert down(n*root(u-q)[0]+F('.0005'),3)==down(n*root(v-q)[1]+F('.0005'),3)
 print(i,'switch, printed bounds, original fixed and scaled comparisons passed')
print('PASS')
