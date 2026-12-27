"""Recreate all summaries from unrounded original measurements."""
from pathlib import Path
from statistics import median
import sys,json,csv
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parent))
from independent_reuse import verify,read,need,base
def summary(folder):
 data=verify(folder); ab=read(folder/'ablation.csv')
 def ix(r,key):return int(r[key])
 main={(r['eta'],r['n']):(r['low'],r['high']) for r in data}
 order=Counter();stats={};allkeys=set()
 for r in ab:
  k=(r['eta'],r['n']);n=int(r['n'])
  need(main[k]==(r['low'],r['high']) and (n in [o*8**i for o in (63,65) for i in range(4)]))
  tag=r['method'];run=r['run']
  need(tag in ('phase','leading') and run in ('1','2'))
  need(sum(ix(r,x) for x in ('prep_ns','invert_ns','orbit_ns'))==ix(r,'total_ns'))
  ct=(r['calls'],r['pairs']);need(stats.setdefault((k,tag),ct)==ct)
  if tag=='phase':need(any((x['eta'],x['n'])==k and (x['calls'],x['pairs'])==ct and x['method']=='phase' for x in data))
  order[k,tag]+=ix(r,'first');allkeys.add((k,tag,run))
 need(len(ab)==len(allkeys)==128 and set(order.values())=={1} and sum(ix(r,'miss') for r in ab)==14)
 def totals(rows,tag,key,rep):
  return sum(ix(r,key) for r in rows if r['method']==tag and int(r['run'])==rep)
 def comp(rows,ablate=False):
  X,Y=('leading','phase') if ablate else ('convex','phase')
  reps=(1,2) if ablate else (1,2,3,4)
  out={}
  for tag in (X,Y):
   def metric(key):return [totals(rows,tag,key,z) for z in reps]
   C=metric('total_ns' if ablate else 'wall_ns')
   P=metric('prep_ns'); U=metric('orbit_ns')
   out[tag]=dict(wall=[x/1e9 for x in C],ex=[(x-y)/1e9 for x,y in zip(C,P)],prep=[x/1e9 for x in P],orbit=[x/1e9 for x in U],cpu=[x/1e9 for x in metric('cpu_ns')] if not ablate else [],calls=metric('calls'),pairs=metric('pairs'),miss=metric('miss'))
  for key in ('wall','ex','pairs','cpu'):
   out[key]=[(1-y/x)*100 for x,y in zip(out[X][key],out[Y][key])]
  return out
 a={}
 for j in range(1,9):a[str(j)]=comp([r for r in data if ix(r,'batch')<=j])
 for t in ['frac','quartic','fixed','band']:
  a[t]=comp([r for r in data if r['model']==t])
 for b in (64,512,4096,32768):
  a['n'+str(b)]=comp([r for r in data if ix(r,'band')==b])
 for eta in sorted(set(r['eta'] for r in data)):
  a['eta'+eta]=comp([r for r in data if r['eta']==eta])
 a['ab']=comp(ab,True)
 a['no_cache']=[]
 for i in range(1,5):
  def cold(tag):
   rs=[r for r in data if ix(r,'run')==i and r['method']==tag]
   charge={r['eta']:ix(r,'prep_ns') for r in rs if ix(r,'miss')}
   return sum(ix(r,'wall_ns')-ix(r,'prep_ns')+charge[r['eta']] for r in rs)/1e9
  a['no_cache'].append([cold('convex'),cold('phase')])
 a['persistent']=[next((j for j in range(1,9) if all(a[str(l)]['wall'][i]>0 for l in range(j,9))),None) for i in range(4)]
 print('cumulative medians and paired reductions')
 for k in list(a)[:-2]:
  r=a[k];x=r['convex' if k!='ab' else 'leading'];y=r['phase']
  print(k,*(round(t,4) for t in (median(x['wall']),median(y['wall']),min(r['wall']),max(r['wall']),min(r['ex']),max(r['ex']))),x['pairs'][0],y['pairs'][0])
 print(a['persistent'],a['no_cache'])
 if '--record' in sys.argv:
  (folder/'summary.json').write_text(json.dumps(a,indent=2))
 if (folder/'summary.json').exists():need(json.loads((folder/'summary.json').read_text())==a)
 print('REUSE PASS')
if __name__=='__main__':summary(Path(sys.argv[1]) if len(sys.argv)>1 else base/'repeated')
