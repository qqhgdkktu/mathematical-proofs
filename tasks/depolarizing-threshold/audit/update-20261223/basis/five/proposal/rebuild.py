"""Rebuild from the numerical seed in a fresh directory, never overwrite the proof."""
import subprocess,sys,os,shutil,tempfile
from pathlib import Path
src=Path(__file__).resolve().parent
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
os.environ['PRICE']='1/1000000'
os.environ['REPAIR']='1,1,1,1,1'
if not __debug__:raise RuntimeError('Assertions required')
with tempfile.TemporaryDirectory() as d:
    p=Path(d)/'proposal'
    shutil.copytree(src,p)
    for args in [('build5.py',),('gamma.py',),('repair.py','seed','first','5e-9','980','0.2214942'),('repair.py','first','mid','3e-9','225','0.2214941'),('repair.py','mid','step','3e-9','680','0.22149409'),('repair.py','step','candidate','3e-9','680','0.22149408'),('publish.py','candidate','new')]:
        subprocess.run([sys.executable,'-B',*args],cwd=p,check=True)
    ref=src.parent/'upper/certificate.json'
    if (p/'new.json').read_bytes()==ref.read_bytes():
        print('Rebuilt byte for byte')
    else:
        import json
        assert json.loads((p/'new.json').read_text())['q']==json.loads(ref.read_text())['q']
        print('Different rounding. Rechecking the candidate.')
        subprocess.run([sys.executable,'-B',str(src.parent/'upper/verify.py'),'new.json'],cwd=p,check=True)
