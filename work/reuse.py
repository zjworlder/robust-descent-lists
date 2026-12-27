"""Python 3.12, single process. Supply a new output directory."""
from pathlib import Path
import sys,csv,json,time,platform,os,datetime
from fractions import Fraction as Q
from time import perf_counter_ns as clock,process_time_ns as cpu
sys.path.insert(0,str(Path(__file__).resolve().parent))
from final_trials import a,check,inv,Z,floor,start,bisect
offset=(-1,1,3,-3,-5,5,7,-7)
def run(p):
 p.mkdir(parents=True,exist_ok=False)
 meta=dict(start=datetime.datetime.now().isoformat(),platform=platform.platform(),processor=platform.processor(),cpu=os.cpu_count(),python=sys.version,kernel=a.S,Z=Z)
 (p/'env.json').write_text(json.dumps(meta,indent=2))
 with (p/'runs.csv').open('x',newline='') as f:
  out=csv.writer(f,lineterminator='\n')
  out.writerow('run batch offset index band n model eta method first miss cached1 cached2 init1 init2 low high calls pairs prep_ns start_ns orbit_ns wall_ns cpu_ns'.split())
  for rep in range(4):
   cache={}
   for b,j in enumerate(offset if rep<2 else offset[::-1],1):
    for idx in range(16):
     i=idx%4;m=64*8**i;n=(64+j)*8**i
     profile=('frac','quartic','fixed','band')[idx//4]
     eta=(None,Q(0),Q(1,4),Q(1,16*4**i))[idx//4]
     order=(rep+idx+b)%2
     for ix,tag in enumerate(('convex','phase')[::1-2*order]):
      c0=cpu();t0=clock()
      key=tag,eta
      miss=key not in cache
      if miss:
       if tag=='phase':
        v,w=a.phase(eta,8192); cache[key]=tuple(map(Q,a.pair(v,w)))
       else:cache[key]=a.itail(Q(1,2),eta)
      v,w=cache[key]
      t1=clock()
      if tag=='convex':
       d=Q(8) if eta is None else Q(101,24)
       g=Q(1,6) if eta is None else Q(1,32)+eta/4
       lo,hi=inv(n,eta,-d-2*w,-2*v/(1+1/(n*g)))
       ini=max(0,floor(lo*Z)-1),min((Z+n-1)//n,-floor(-hi*Z))
      else:ini=start('phase',n,eta,(v,w))
      t2=clock()
      (l,h),(calls,pairs)=bisect(n,eta,tag,ini)
      t3=clock();c1=cpu()
      if ix==0:ref=l,h
      check((l,h)==ref and (h-l)*Z==1)
      if tag=='phase':init=(int(ini*Z),0)
      else:init=ini
      out.writerow([rep+1,b,j,idx,m,n,profile,str(eta),tag,int(ix==0),int(miss),v,w,*init,int(l*Z),int(h*Z),calls,pairs,t1-t0,t2-t1,t3-t2,t3-t0,c1-c0])
     f.flush()
    print(rep+1,b,datetime.datetime.now().isoformat(),flush=True)
   check(len(cache)==14)
 meta['end']=datetime.datetime.now().isoformat()
 (p/'env.json').write_text(json.dumps(meta,indent=2))
if __name__=='__main__':run(Path(sys.argv[1]))
