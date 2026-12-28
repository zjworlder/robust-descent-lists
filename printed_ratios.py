"""Repeat contact, first-arrival, switching and marginal checks with 32-place inputs."""
from pathlib import Path
from fractions import Fraction as Q
import subprocess,shutil,json,csv,sys
p=Path(__file__).resolve().parent
g=p
import tempfile
with tempfile.TemporaryDirectory() as directory:
 w=Path(directory)
 (w/'work/geometry').mkdir(exist_ok=True,parents=True)
 orig=json.loads((g/'work/geometry/wing_certificates.json').read_bytes())
 terms={}
 for i in ['1_station','2_station']:
  terms[i]={}
  for k in 'pq':
   value=Q(orig[i][k]); rounded='0.'+str(int(value*10**32)).zfill(32)
   assert 0<=value-Q(rounded)<Q(1,10**32)
   terms[i][k]=rounded
 assert terms==json.loads((g/'reference/printed_ratios.json').read_bytes())
 (w/'work/geometry/wing_certificates.json').write_text(json.dumps(terms))
 shutil.copyfile(g/'verify.py',w/'verify.py')
 for f,key in [('cert','contacts.json'),('counts','passage.csv'),('steps','limits.csv'),('marginal','marginal.csv')]:
  shutil.copyfile(g/(f+'.py'),w/(f+'.py'))
  with open(w/(f+'.log'),'wb')as o:
   ret=subprocess.run([sys.executable,'-B','-I',f+'.py'],cwd=w,stdout=o,stderr=subprocess.STDOUT)
   if ret.returncode:raise RuntimeError((w/(f+'.log')).read_text(errors='replace')[-1600:])
  parse=lambda f:json.loads(f.read_bytes()) if key.endswith('json') else list(csv.reader(f.read_text().splitlines()))
  assert parse(w/key)==parse(g/'reference'/key),key
  print(key,'matched',flush=True)
 print('PASS')
