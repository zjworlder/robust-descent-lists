"""Two-row, two-state stress test. Exact rational vertex enumeration."""
from fractions import Fraction as Q
from itertools import combinations,product
from pathlib import Path
import io,csv,sys
def solve(H):
 A=[list(map(Q,row))for row in H];n=len(A)
 for j in range(n):
  p=next((k for k in range(j,n)if A[k][j]),None)
  if p is None:return
  A[j],A[p]=A[p],A[j]
  a=A[j][j];A[j]=[v/a for v in A[j]]
  for i in range(n):
   if i!=j:
    a=A[i][j];A[i]=[x-a*y for x,y in zip(A[i],A[j])]
 return [r[-1]for r in A]
def vmax(c,group,full):
 # simplex inequality, nonnegative coordinates and hypographs of all rows
 dim=2+full
 rows=[[(2,0,c),(0,1,c)],[(1,0,c),(0,2,c)]]
 H=[[1]*dim+[0,1]]+[[int(j==k)*(-1)for k in range(dim)]+[0,0]for j in range(dim)]
 for i in group:
  for row in rows[i]:H.append([-v for v in row[:dim]]+[1,0])
 values=[]
 for subset in combinations(H,dim+1):
  X=solve(subset)
  if X and all(sum(a*b for a,b in zip(row,X))<=row[-1]for row in H):values.append(X[-1])
 return max(values)
def independent(c,full):
 return [vmax(c,g,full)for g in [(0,),(1,),(0,1)]]
f=io.StringIO();w=csv.writer(f,lineterminator='\n')
w.writerow('third probe error threshold overlap full_gain segment_gain full_list segment_list'.split())
for c in map(Q,['9/20','1/2','11/20','3/5','37/60','31/50','5/8','16/25','2/3']):
 aa=independent(c,True);bb=independent(c,False)
 assert aa[:2]==bb[:2]==[Q(2,3)]*2
 assert aa[2]==max(Q(1,2),c) and bb[2]==Q(1,2)
 for p,h,tau in product([Q(1,4),Q(1,2),Q(1)],[Q(2,5),Q(1,2),Q(3,5)],[Q(3,5),Q(5,8)]):
  nu=h*p;overlap=-p/2+nu>=p/2-nu
  def count(obs):
   if obs[2]>tau and obs[2]>=max(obs[:2])-Q(1,20):return 1
   return 'inf' if overlap else 2
  assert count(bb)==('inf' if overlap else 2)
  assert count(aa)==(1 if c>tau and c>=Q(37,60)else ('inf'if overlap else 2))
  w.writerow([c,p,nu,tau,int(overlap),aa[2],bb[2],count(aa),count(bb)])
p=Path(__file__).with_suffix('.csv')
if '--record' in sys.argv and not p.exists():p.write_text(f.getvalue(),encoding='utf8',newline='')
assert p.read_text()==f.getvalue()
print('162 cases PASS')
