"""Reproduce the direct certificate from the previous approximate iterate."""
from pathlib import Path
import tempfile,subprocess,sys,os,shutil,json
if not __debug__: raise RuntimeError("Enable assertions")
src=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',
         OMP_NUM_THREADS='1',PRICE='0',REPAIR='1,1,1,1,1')
steps=[('build5.py',),('gamma.py',),('repair.py','seed','zero','2e-9','1020','.221494011'),
       ('repair.py','zero','m49395','2e-9','500','.22149395'),
       ('repair.py','m49395','m49397','3e-9','350','.22149397'),
       ('repair.py','m49397','m49396','2.5e-9','380','.22149396'),
       ('publish.py','m49396','new')]
with tempfile.TemporaryDirectory() as d:
    p=Path(d)/'proposal'
    shutil.copytree(src,p)
    for args in steps:
        subprocess.run([sys.executable,'-Bu',*args],cwd=p,check=True,env=env)
    ref=src.parent/'upper/certificate.json'
    if (p/'new.json').read_bytes()==ref.read_bytes():
        print('Rebuilt byte for byte')
    else:
        assert json.loads((p/'new.json').read_text())['q']==json.loads(ref.read_text())['q']
        print('Different rounding. Rechecking the candidate.')
        subprocess.run([sys.executable,'-B',str(src.parent/'upper/verify.py'),'new.json'],cwd=p,check=True,env=env)
