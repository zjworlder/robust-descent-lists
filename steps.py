import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from counts import *
cs=json.loads((W/'contacts.json').read_bytes())
with (W/'limits.csv').open('w',newline='')as out:
 w=csv.writer(out);w.writerow('pair model K lo hi'.split())
 for i in [1,2]:
  for box in [0,1]:
   c,d=pair(i)
   for K in range(3,13):
    N=10**13;l=0;u=int(F(cs[f'{i}{box}']['nu'])*N)
    while u-l>1:
     mid=(u+l)//2
     if count(c,d,F(mid,N),box,28,K)<=K:l=mid
     else:u=mid
    assert both(i,box,F(l,N))==K and both(i,box,F(u,N))==K+1
    w.writerow([i,box,K,fmt(F(l,N),13),fmt(F(u,N),13)]);out.flush()
print('40 switching radii PASS')
