"""Check the tables, reports and exact integer endpoints without generating new candidates."""
import sys,csv,json
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent))
import exact,independent_cap,gap_logic,radius
R=exact.root
def check(q,tag):
    if not q:raise ValueError(tag)
def rows(f):
    with (R/f).open(encoding='utf8') as p:return list(csv.reader(p))
def run():
    table=rows('by_box.csv');A=json.loads((R/'certificates.json').read_bytes())
    check(table[0]==['seed',*A] and len(table)==83 and {r[0]for r in table[1:]}==set(exact.records()),'rows')
    for v in table[1:]:
        s=v[0];counts=list(map(int,v[1:]))
        check(counts==sorted(counts)==[len(a[s]['x'])for a in A.values()],s)
    m=[max(map(lambda r:int(r[i]),table[1:])) for i in range(1,len(table[0]))]
    check(m==[3,5,8,9,9,9,10,13,18,22],'minima')
    cc,stats=exact.run();J=independent_cap.run()
    check(cc['0.0165']=={2:5,3:64,4:4,5:5,6:2,7:1,9:1},'frequency')
    check(stats==dict(slabs=2741,points=76867,quadratics=1862090,reports=2741),'totals')
    tab=rows('nine.csv')[1:]
    r=A['0.0165']['820085'];B=J['0.0165','820085']
    check(len(tab)==len(B)==9 and len(A['0.0165']['820110']['x'])==7,'limiting sizes')
    for i,row in enumerate(tab):
        check([F(v)for v in row]==[i+1,F(r['y'][i]),F(r['y'][i+1]),F(r['x'][i]),*B[i]],'nine')
    check(min(n[1]-b[2]for b,n in zip(B,B[1:]))>F('.00000224'),'strict separation')
    for arg in ['.016524705982553','.016524705982554']:
        check(radius.below(F(arg),exact.records())==arg.endswith('3'),'boundary sign')
    gap_logic.run()
    print('PASS: 82 boxes, 10 radii, 15 analytic controls. Exact uniform counts',m)
if __name__=='__main__':run()
