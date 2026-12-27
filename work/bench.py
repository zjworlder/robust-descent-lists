"""Single-process regeneration from raw six-entry rows and supplied supports."""
from pathlib import Path
import csv,sys,json,os,platform,time,ctypes,hashlib
from collections import Counter
from fractions import Fraction as Q
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'boxes'))
from locate import case
import exact as x, independent_cap as w
now=time.perf_counter_ns
levels='0.006 0.015 0.01648 0.01649 0.0165 0.016507 0.01651 0.016524 0.0165247 0.0165247058 0.011 0.016495 0.016509 0.0165245'.split()
focus=['820000','820085','820170']
sub=[levels[j] for j in (0,4,6,7,9)]
def peak():
    if sys.platform=='win32':
        class M(ctypes.Structure):
            _fields_=[('cb',ctypes.c_uint),('pf',ctypes.c_uint)]+[(k,ctypes.c_size_t) for k in 'abcdefgh']
        m=M();m.cb=ctypes.sizeof(m)
        x.check(ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(-1),ctypes.byref(m),m.cb),'memory')
        return m.a
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1 if sys.platform=='darwin' else 1024)
def inputs():
    a=x.records()
    dat={k:(u,d) for k,u,d in w.raw()}
    x.check(a=={k:v[0] for k,v in dat.items()},'raw')
    return dat
def audit(t,raw,r,s):
    stat=Counter()
    x.upper(t,r,s,stat);x.lower(t,r,s,stat)
    return stat
def check2(t,raw,r,s):
    y=s['y'];u,v,a,g,e=t
    z=w.intervals(s['packing'],r,raw)
    w.ok(len(z)==len(s['x'])==len(y)-1 and y[0]==-w.c-r and y[-1]==w.c+r,'scope')
    for i,h in enumerate(s['x']):
        w.ok(-a<=h<=1-a and y[i]<y[i+1],'ranges')
        w.half(t,h,min(w.c,y[i+1]+r))
        w.half((v,u,1-a,g,e),-h,min(w.c,-y[i]+r))
def run(out):
    start=now()
    dat=inputs()
    meta=dict(python=platform.python_version(),system=platform.system(),cpu=os.environ.get('PROCESSOR_IDENTIFIER',platform.machine()),setup_ns=now()-start,baseline_peak=peak())
    rows=[];fresh={}
    for j in range(6):
        for n in (levels if j==0 else sub):
            for k in (dat if j==0 else focus):
                t,m=dat[k];r=Q(n);stage='generate'
                try:
                    a=now()
                    s=case(t,r)
                    b=now();stage='verifyA'
                    st=audit(t,m,r,s)
                    c=now();stage='verifyB'
                    check2(t,m,r,s)
                    d=now()
                    digest=hashlib.sha256(json.dumps(s,default=str,sort_keys=True).encode()).hexdigest()
                    if not j:fresh[k,n]=digest
                    x.check(fresh[k,n]==digest,'repeat')
                    rows.append([j,k,n,'ok',len(s['x']),st['slabs'],st['reports'],st['quadratics'],b-a,c-b,d-c,d-a,digest])
                except Exception as problem:
                    rows.append([j,k,n,stage+'/'+repr(problem)]+['']*9)
        print('pass',j,len(rows),flush=True)
    meta.update(peak_bytes=peak(),wall_ns=now()-start)
    # Only after timing all solves, compare the ten historical radii.
    ref={a['seed']:a for a in csv.DictReader((root/'boxes/by_box.csv').read_text().splitlines())}
    for j,k,n,status,l,*_ in rows:
        if status=='ok' and n in levels[:10]:x.check(l==int(ref[k][n]),'historical count')
    out.mkdir(exist_ok=True,parents=True)
    (out/'machine.json').write_text(json.dumps(meta,indent=2))
    with (out/'bench.csv').open('w',newline='') as f:
        obj=csv.writer(f);obj.writerow('repeat seed radius status count slabs reports quadratics gen_ns polygon_ns cap_ns total_ns sha256'.split());obj.writerows(rows)
    print(meta,Counter(s[3] for s in rows))
if __name__=='__main__':run(Path(sys.argv[1]))
