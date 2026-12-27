"""Portable verification of Online Resource 2. Run with Python 3.12."""
from pathlib import Path
from hashlib import sha256
import csv,subprocess,sys,zipfile,io,json,tempfile
from fractions import Fraction as Q
base=Path(__file__).resolve().parent
def run(f,where,*args):
    cmd=[sys.executable,'-I','-B','-X','utf8',str(where/f),*args]
    r=subprocess.run(cmd,capture_output=True,cwd=where)
    if r.returncode:raise ArithmeticError((f,r.stdout.decode()[-300:],r.stderr.decode()[-1040:]))
    print(f,r.stdout.decode().strip().splitlines()[-1][:185],flush=True)
def integrity():
    for item in (base/'CONTENTS.sha256').read_text().splitlines():
        d,f=item.split('  ',1)
        if sha256((base/f).read_bytes()).hexdigest()!=d:raise ValueError(f)
def require(v,s):
    if not v:raise ValueError(s)
integrity()
run('prefix.py',base)
u=base/'boxes'
with tempfile.TemporaryDirectory() as d:
    a=Path(d)
    with zipfile.ZipFile(u/'previous.zip') as z:
        require(all((a/k).resolve().is_relative_to(a.resolve()) for k in z.namelist()),'paths')
        z.extractall(a)
    run('支撑面/check_faces.py',a,'--check')
    run('roundoff.py',a,'--verify')
for f in ['certificate.py','crosscheck.py','independent.py','audit_counts.py','full_domain.py']:run(f,u)
for f in ['wing.py','audit.py','critical.py']:run(f,base/'geometry')
c=base/'contact'
for f in ['counts.py','independent.py','bridges.py','phase.py','check_phase.py','crossover.py','endpoints.py','independent24.py']:run(f,c)
def rows(p):return list(csv.DictReader(p.read_text().splitlines()))
data=rows(u/'by_box.csv')
require(len(data)==82 and [max(int(r[t]) for r in data) for t in list(data[0])[1:]]==[3,5,8,9,9,9,10,13,18,22],'cap')
phase=rows(c/'uniform.csv')
bounds=[7485,953,220,149,144038,13295,966,93,17202,1000,137,66,68201,8978,758,82]
require(len(phase)==16 and all(max(abs(Q(r[f]))for f in ('residual_lo','residual_hi'))<=Q(b,100000) for r,b in zip(phase,bounds)),'phase')
require((c/'wing_certificates.json').read_bytes()==(base/'geometry/wing_certificates.json').read_bytes(),'wing inputs')
require((c/'sides.csv').read_bytes()==(u/'sides.csv').read_bytes(),'slope inputs')
scale=10**38
for value,success in [('0.03995222779461',True),('0.03995222779462',False)]:
    slack=(Q('0.08')-2*Q(value))*100*scale
    require(slack.denominator==1,'units')
    x=-scale//2
    for j in range(64):
        require(x<scale//2,'early crossing')
        x+=int(slack)+(x*x*(8*x*x+scale*scale))//(16*scale**3)+int(not success)
    require((x>=scale//2)==success,'65-budget sign')
    print('budget',value,'lower' if success else 'upper','residual ticks',x-scale//2)
run('allocation.py',base)
run('reproduce.py',base)
integrity()
print('PASS')
