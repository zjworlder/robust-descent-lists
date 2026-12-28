"""Check the 48 asymmetric matrix pairs and the 54 normalized decisions."""
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
from scipy.optimize import linprog
from collections import Counter
import csv
w=Path(__file__).resolve().parent
def vertex(A):
 A=[list(map(F,r))for r in A]
 for i in range(4):
  k=next((j for j in range(i,4) if A[j][i]),None)
  if k==None:return None
  A[k],A[i]=A[i],A[k];q=A[i][i];A[i]=[a/q for a in A[i]]
  for j in range(4):
   if j!=i:A[j]=[a-A[j][i]*b for a,b in zip(A[j],A[i])]
 return [r[-1] for r in A]
def exact(M):
 C=[[-1,0,0,0,0],[0,-1,0,0,0],[0,0,-1,0,0],[1,1,1,0,1]]+[[-x,-y,-z,1,0]for x,y,z in M]
 return max(p[3]for A in combinations(C,4)if (p:=vertex(A))and all(sum(x*y for x,y in zip(r,p))<=r[4]for r in C))
def lp(M):
 v=linprog([0,0,0,-1],A_ub=[[-x,-y,-float(z),1] for x,y,z in M]+[[1,1,1,0]],b_ub=[0]*len(M)+[1],bounds=[(0,None)]*3+[(None,None)],method='highs')
 assert v.success
 return -v.fun
counts=Counter()
grid=[]
for i,j in product(range(6),range(8,16)):
 a,b=F(i,10),F(j,20)
 M=[(2,0,a),(0,1,b),(1,0,b),(0,2,a)]
 optimum=F(1,2)if b<=F(1,2)else (2*b-a)/(1+2*b-2*a)
 assert a+2*b<=2 and min(a,b)<=F(1,2)
 for T,truth in [(M,optimum),(M[:2],F(2,3)),(M[2:],F(2,3))]:
  assert exact(T)==truth and abs(lp(T)-float(truth))<1e-11
 # ordered pair 1,2: (min row of M1)/2+(min row of M2)/2 <= 1 -> not critical
 # ordered pair 2,1: min row of M1 + min row of M2 <= 1
 for k,l in product(range(2),repeat=2):
  u,w2=[2,1][k],[1,2][l]
  rows=[[float(-x),float(-y),float(-z),int(t<2),int(t>=2)]for t,(x,y,z)in enumerate(M[2*k:2*k+2]+M[2*l:2*l+2])]
  v=linprog([0,0,0,-1/u,-1/w2],A_ub=rows+[[1,1,1,0,0]],b_ub=[0]*4+[1],bounds=[(0,None)]*3+[(None,None)]*2,method='highs')
  assert v.success and (-v.fun>1+1e-10)==(k==1 and l==0 and b>F(1,2))
 grid.append([str(i),str(j),str(a),str(b),str(optimum),str(int(b>F(1,2))),str(int(optimum>=F(37,60))),str(int(optimum>F(5,8)))])
 counts[b>F(1,2),optimum>=F(37,60),optimum>F(5,8)]+=1
 if optimum>=F(37,60):print(i,j,optimum)
print('Failure,weak,strict:',counts)
data=list(csv.DictReader((w/'correlated.csv').open()))
unique={(F(r['third']),F(r['error'])/F(r['probe']),F(r['threshold']),r['full_list'],r['segment_list'])for r in data}
print(len(unique),Counter((r[-2],r[-1])for r in unique))
assert len(unique)==54 and sum(r[-2]!=r[-1]for r in unique)==21
assert counts=={(True,False,False):24,(False,False,False):18,(True,True,True):4,(True,True,False):2}
assert grid==list(csv.reader((w/'reference/asymmetric.csv').read_text().splitlines()))[1:]
print('PASS')