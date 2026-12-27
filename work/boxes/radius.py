"""Fast certificate path for a supplied nonnegative rational radius on the 82 fixed boxes.
An unverified search is never returned as an optimum. See the exact algebraic recurrence in the paper.
"""
from pathlib import Path
import sys,json
from fractions import Fraction as Q
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parent))
import exact,locate
def below(n,rows):
    if n<Q('.01652470598255'):return True
    if n>=Q('.016524705982555'):return False
    u,w,t,g,e=rows['820085']
    U=u+(2*e-(1-t)*e-2*n)/t
    return (U+w-e)*(g/w+Q('.02')/U)>2*n
def solve(n,full=False):
    if n<0:raise ValueError('nonnegative observation radius required')
    rows=exact.records()
    if not below(n,rows):return dict(status='IMPOSSIBLE',reason='Theorem S1',seed=820085)
    table=json.loads((exact.root/'certificates.json').read_bytes())
    key=next((k for k in table if Q(k)==n),None)
    # Use a certified sandwich if the interval includes the requested radius.
    if not full and key is None and Q('.01649')<=n<=Q('.016507'):
        info=Counter()
        exact.lower(rows['820085'],Q('.01649'),table['0.01649']['820085'],info)
        for seed,t in rows.items():
            item=table['0.016507'][seed]
            exact.upper(t,Q('.016507'),item,info)
            if len(item['x'])>9:raise ValueError('plateau upper')
        if info['reports']!=9:raise ValueError('plateau lower')
        return dict(status='PROVED',minimum=9,method='monotonicity',upper_archive='0.016507',lower_archive='0.01649')
    summary={};proofs={};failed=[]
    for seed,t in rows.items():
        try:
            r=table[key][seed] if key else locate.case(t,n)
            stats=Counter()
            exact.upper(t,n,r,stats);exact.lower(t,n,r,stats)
            summary[seed]=len(r['x'])
            if full:proofs[seed]=r
        except (ValueError,ArithmeticError,TypeError) as err:
            failed.append([seed,str(err)])
    if failed:return dict(status='UNRESOLVED',reason='No matched rational certificates. Apply the exact recursion in Theorem 1 after the finiteness test in Section 2.3.',failures=failed)
    m=max(summary.values())
    out=dict(status='PROVED',minimum=m,limiting=[k for k,v in summary.items() if v==m],by_box=summary)
    if full:out['certificates']=proofs
    return out
if __name__=='__main__':
    if len(sys.argv)<2:raise SystemExit('radius.py DECIMAL_OR_FRACTION [--full]')
    result=solve(Q(sys.argv[1]),'--full' in sys.argv[2:])
    print(json.dumps(result,separators=(',',':')))
    if result['status']=='UNRESOLVED':raise SystemExit(2)
