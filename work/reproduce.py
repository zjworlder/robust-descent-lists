"""Regenerate new measurements separately. Compare outcomes and work, not elapsed time."""
from pathlib import Path
import csv,sys,subprocess,tempfile
base=Path(__file__).resolve().parent
def read(path):
    return [{k:v for k,v in x.items() if k!='ns' and not k.endswith('_ns')}for x in csv.DictReader(path.read_text().splitlines())]
with tempfile.TemporaryDirectory() as temp:
    for task,out in [('bench',['bench']),('sample',['sample']),('decision',['errors','decisions']),('search',['search']),('review',[]),('lift_test',[]),('fractional',['fractional']),('final_trials',['matched','phase_setup','convex'])]:
        p=subprocess.run([sys.executable,'-I','-B','-X','utf8',str(base/(task+'.py')),temp],check=True,capture_output=True)
        print(task,p.stdout.decode('utf8').strip().splitlines()[-1][:182],flush=True)
        for n in out:
            k=n+'.csv'
            if read(base/'measured'/k)!=read(Path(temp)/k):raise ArithmeticError(k)
print('NEW EVIDENCE PASS')
