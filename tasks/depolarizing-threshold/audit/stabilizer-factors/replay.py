"""Reproduce the two arguments offline. Run with CPython 3.12 and no -O."""
from pathlib import Path
import hashlib,sys,subprocess
if not __debug__:raise SystemExit('enable assertions')
base=Path(__file__).resolve().parent
for row in (base/'SHA256SUMS').read_text().splitlines():
    digest,name=row.split('  ',1)
    if hashlib.sha256((base/name).read_bytes()).hexdigest()!=digest:raise ValueError(name)
print('Integrity PASS',flush=True)
for script in ['envelope','control','symbolic','audit','sharp/small','sharp/graph_check','sharp/sharp','cover']:
    path=base/(script+'.py')
    print(script,flush=True)
    subprocess.run([sys.executable,'-B',path.name],cwd=path.parent,check=True)
print('REPLAY PASS')
