"""Reproduce in a new directory. No network access is needed."""
from pathlib import Path
import os,sys,shutil,subprocess,hashlib
base=Path(__file__).resolve().parent
if len(sys.argv)<2:raise SystemExit('Usage: python run.py workbook.xlsx [output_directory] [--figures]')
book=Path(sys.argv[1]).resolve()
if hashlib.sha256(book.read_bytes()).hexdigest()!=(base/'input.sha256').read_text().strip():raise SystemExit('Input SHA-256 mismatch')
out=Path(sys.argv[2] if len(sys.argv)>2 and sys.argv[2]!='--figures' else 'results').resolve()
out.mkdir(exist_ok=False,parents=True)
for p in base.iterdir():
 if p.suffix in ['.R','.py'] or p.name=='input.sha256':shutil.copy(p,out)
from workbook import extract
extract(book,out)
def run(*cmd):subprocess.run(cmd,cwd=out,check=True)
run(os.getenv('RSCRIPT','Rscript'),'reproduce.R',str(book))
run(sys.executable,'summaries.py')
run(os.getenv('RSCRIPT','Rscript'),'verify_paired.R')
run(os.getenv('RSCRIPT','Rscript'),'additional_checks.R','.')
import csv
def table(name):
 with (out/(name+'.csv')).open(encoding='utf-8-sig')as h:return list(csv.DictReader(h))
for n,a in [('coverage','expected_coverage'),('id_check','expected_id')]:
 x,y=table(n),table(a)
 for row in x+y:
  for key in ('medianN','Nshare'):
   if row.get(key):row[key]=float(row[key])
 if x!=y:raise ValueError(n+' mismatch')
print('Coverage and identification sets verified.')
if '--figures' in sys.argv:
 run(sys.executable,'flow.py')
 run(sys.executable,'figures.py')
 run(sys.executable,'jbi.py',str(book))

