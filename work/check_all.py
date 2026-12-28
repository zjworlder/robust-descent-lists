"""Check the input archive, geometric model and measured cases. Run with Python 3.12."""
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
run('bridges.py',c)
run('reflected.py',c)
def rows(p):return list(csv.DictReader(p.read_text().splitlines()))
data=rows(u/'by_box.csv')
require(len(data)==82 and [max(int(r[t]) for r in data) for t in list(data[0])[1:]]==[3,5,8,9,9,9,10,13,18,22],'cap')
require((c/'wing_certificates.json').read_bytes()==(base/'geometry/wing_certificates.json').read_bytes(),'wing inputs')
require((c/'sides.csv').read_bytes()==(u/'sides.csv').read_bytes(),'slope inputs')
run('allocation.py',base)
run('reproduce.py',base)
integrity()
print('PASS')
