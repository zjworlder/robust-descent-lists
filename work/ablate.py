"""Matched expanding searches, differing only in the phase correction."""
from pathlib import Path
import sys,csv
sys.path.insert(0,str(Path(__file__).resolve().parent))
from final_trials import clock,Q,start,bisect,a,check,Z
def run(dest):
 with dest.open('x',newline='') as f:
  w=csv.writer(f,lineterminator='\n')
  w.writerow('run batch model eta n method first miss low high calls pairs prep_ns invert_ns orbit_ns total_ns'.split())
  for i in range(2):
   cache={}
   for b,j in enumerate([(-1,1),(1,-1)][i]):
    for t in range(16):
     k=t%4;n=(64+j)*8**k
     eta=[None,Q(0),Q(1,4),Q(1,16*4**k)][t//4]
     for ix,tag in enumerate(('phase','leading')[::1-2*((t+(j==1)+i)%2)]):
      z=clock()
      miss=tag=='phase' and eta not in cache
      if miss:cache[eta]=tuple(map(Q,a.pair(*a.phase(eta,8192))))
      corr=(0,0) if tag=='leading' else cache[eta]
      r=clock()
      v=start('phase',n,eta,corr)
      s=clock()
      (l,h),(calls,pairs)=bisect(n,eta,'phase',v)
      u=clock()
      if ix==0:ref=l,h
      check(ref==(l,h))
      w.writerow([i+1,b+1,['frac','quartic','fixed','band'][t//4],str(eta),n,tag,int(ix==0),int(miss),int(l*Z),int(h*Z),calls,pairs,r-z,s-r,u-s,u-z])
     f.flush()
    print('completed',i+1,b+1,flush=True)
if __name__=='__main__':run(Path(sys.argv[1]))
