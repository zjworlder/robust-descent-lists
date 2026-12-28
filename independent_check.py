from pathlib import Path
import csv,sys,math
from fractions import Fraction as Q
from scipy.optimize import linprog
from scipy.integrate import quad
from collections import Counter
w=Path(__file__).resolve().parent
def rows(f):return list(csv.DictReader((w/f).read_text().splitlines()))
r=rows('correlated.csv')
assert len(r)==len({(t['third'],t['probe'],t['error'],t['threshold'])for t in r})==162
for x in r:
 c,q,e,t=[float(Q(x[k])) for k in ['third','probe','error','threshold']]
 for full in [True,False]:
  cuts=[[2,0,c],[0,1,c],[1,0,c],[0,2,c]]
  v=linprog([0,0,0,-1],A_ub=[[-i for i in rr]+[1]for rr in cuts]+[[1,1,1,0]],b_ub=[0]*4+[1],bounds=[(0,None)]*2+[(0,None if full else 0),(None,None)],method='highs')
  assert v.success
  gain=-v.fun
  assert abs(gain-float(Q(x['full_gain' if full else 'segment_gain'])))<1e-10
  count='1' if gain>t+1e-9 and gain>=2/3-.05-1e-9 else '2' if 2*e<q-1e-9 else 'inf'
  assert count==x['full_list' if full else 'segment_list']
print('Independent linear program for 324 joint values',Counter((a['full_list'],a['segment_list'])for a in r))
assert Counter((a['full_list'],a['segment_list'])for a in r)=={('inf','inf'):66,('1','inf'):42,('2','2'):33,('1','2'):21}
print('PASS')
