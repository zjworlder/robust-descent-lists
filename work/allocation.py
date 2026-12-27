from pathlib import Path
import csv,collections,sys
p=Path(__file__).resolve().parent
rows=list(csv.DictReader((p/'measured/bench.csv').read_text().splitlines()))
g=collections.defaultdict(dict)
for x in rows:
 if x['repeat']!='0':continue
 r=x['radius'];i=x['seed']
 assert i not in g[r] and x['status']=='ok'
 g[r][i]=int(x['count'])
assert len(g)==14
prev=None
s='radius,cap,at_cap,changed,over_three,total,reserved,excluding_820085,cap_excluding_820085\n'
for r,x in sorted(g.items(),key=lambda t:float(t[0])):
 assert len(x)==82
 if prev:
  assert x.keys()==prev.keys() and all(x[i]>=prev[i] for i in x)
 c=max(x.values());a=[x[i] for i in x if i!='820085']
 vals=[r,c,list(x.values()).count(c),sum(x[i]>prev[i] for i in x) if prev else '-',sum(z>3 for z in x.values()),sum(x.values()),c*82,sum(a),max(a)]
 s+=','.join(map(str,vals))+'\n'
 prev=x
if '--write' in sys.argv:(p/'allocation.csv').write_bytes(s.encode())
assert (p/'allocation.csv').read_text()==s
print(s)
