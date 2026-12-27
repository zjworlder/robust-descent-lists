"""Online Resource 2. Run with CPython 3.12, -I -B -X utf8. No network access needed."""
from pathlib import Path
import tempfile,hashlib,shutil,sys,subprocess,csv,io,json,os
from time import perf_counter
if not __debug__:raise RuntimeError('Do not disable assertions')
src=Path(__file__).resolve().parent
start=perf_counter()
def integrity():
 for line in (src/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
  expected,file=line.split('  ',1)
  path=(src/file).resolve()
  if not path.is_relative_to(src) or not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest()!=expected:raise ValueError(file)
def equivalent(z):
 if z.suffix=='.json':return json.loads(z.read_bytes())
 return list(csv.reader(io.StringIO(z.read_text(encoding='utf-8-sig'))))
def call(d,name):
 p=subprocess.run([sys.executable,'-I','-B','-X','utf8',name+'.py'],cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,encoding='utf8',errors='replace')
 print(name,p.stdout[-230:].strip(),flush=True)
 if p.returncode:raise RuntimeError(p.stdout[-2500:])
def run():
 if sys.argv[1:] not in ([],['--dual'],['--plots']):raise SystemExit('run_all.py [--dual | --plots]')
 integrity()
 with tempfile.TemporaryDirectory() as td:
  w=Path(td)/'copy'
  shutil.copytree(src,w)
  if len(sys.argv)==1:
   for file in ['check_all','study']:call(w/'work',file)
  for file in ['cert','counts','steps','verify','marginal','seed_audit','audit_2','gate']:call(w,file)
  for name in ['contacts.json','limits.csv','passage.csv','marginal.csv','seed_checks.csv']:
   if equivalent(w/name)!=equivalent(src/'reference'/name):raise ValueError('Reproduction failed: '+name)
  print('MATCH: four contacts, 40 switches, 44 capacities, 12 budget pairs, 128 seed checks',flush=True)
  if sys.argv[1:]==['--plots']:
   for file in ['figures','more_plots','other']:call(w,file)
   for name in ['1','2','3','4','5','6','7','8','9','S1','S2','S3','S4','S5']:
    assert (w/'plots'/('Fig'+name+'.png')).is_file()
   out=Path.cwd()/'regenerated_figures'
   shutil.copytree(w/'plots',out)
   print(out)
 integrity()
 print('Elapsed seconds',round(perf_counter()-start,2))
 print('PASS')
if __name__=='__main__':run()
