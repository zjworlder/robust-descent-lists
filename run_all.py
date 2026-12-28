"""Robust common descent. Run with CPython 3.12, -I -B -X utf8. No network access needed."""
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
 if sys.argv[1:] not in ([],['--plots'],['--independent']):raise SystemExit('run_all.py [--plots | --independent]')
 integrity()
 with tempfile.TemporaryDirectory() as td:
  w=Path(td)/'copy'
  shutil.copytree(src,w,ignore=shutil.ignore_patterns('.git','.venv','__pycache__','regenerated_figures'))
  if sys.argv[1:]==['--independent']:
   for file in ['independent_check','asymmetric','adjacent']:call(w,file)
   integrity()
   print('PASS')
   return
  if not sys.argv[1:]:
   call(w/'work','check_all')
   for file in ['witnesses','printed_ratios']:call(w,file)
  for file in ['cert', 'counts', 'steps', 'verify', 'marginal', 'gate', 'correlated']:call(w,file)
  for name in ['contacts.json', 'limits.csv', 'passage.csv', 'marginal.csv']:
   if equivalent(w/name)!=equivalent(src/'reference'/name):raise ValueError('Reproduction failed: '+name)
  if sys.argv[1:]:
   for file in ['figures', 'more_plots', 'other', 'newplot']:call(w,file)
   out=Path.cwd()/'regenerated_figures'
   out.mkdir()
   for old,new in {'1': '2', '2': '3', '3': '4', '4': '5', '5': '6', '6': '7', 'S5': '8', 'Extra': '1'}.items():
    shutil.copyfile(w/'plots'/('Extra.png' if old=='Extra' else 'Fig'+old+'.png'),out/('Fig'+new+'.png'))
 integrity()
 print('Elapsed seconds',round(perf_counter()-start,2))
 print('PASS')
if __name__=='__main__':run()
