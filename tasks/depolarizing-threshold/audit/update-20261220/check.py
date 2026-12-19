"""Reproduce the local proof, the exterior cut and the global bound, then search.
Run in CPython 3.12 without -O. Working files for optional proposal regeneration
are created only in a temporary directory.
"""
import argparse,hashlib,json,sys,os,subprocess,re,tempfile,shutil
from fractions import Fraction
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions')
base=Path(__file__).resolve().parent
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'

def run(*args,root=base):
    print('\nRunning',' '.join(args),flush=True)
    s=subprocess.run([sys.executable,'-B',*args],cwd=root,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    print(s.stdout.rstrip(),flush=True)
    if s.returncode:raise SystemExit(s.returncode)
    return s.stdout

def proposal():
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'proposal'
        shutil.copytree(base/'proposal',path)
        for args in [('build5.py',),('gamma.py',),('repair.py','seed','repaired','6e-9','260'),('publish.py','repaired','rebuilt')]:
            run(*args,root=path)
        if (path/'rebuilt.json').read_bytes()==(base/'upper/certificate.json').read_bytes():
            print('Proposal reproduced byte for byte')
        else:
            print('Different rounding. Checking regenerated certificate as a new candidate.')
            run('upper/verify.py',str(path/'rebuilt.json'))
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode',choices=['all','quick','exact','search','rebuild'],default='all')
    mode=parser.parse_args().mode
    if mode=='rebuild':return proposal()
    if mode in ('all','quick','exact'):
        run('geometry.py')
        run('lift.py')
        run('station_test.py')
    if mode in ('all','exact'):
        s=run('local5/strong.py','.00055','.00219','.00177')
        assert 'ALL NORMAL BLOCKS PASS 10 96 2095' in s
        data=(base/'upper/certificate.json').read_bytes()
        print('Certificate SHA256',hashlib.sha256(data).hexdigest())
        t=json.loads(data)
        assert Fraction(t['q'])==Fraction(55377,250000)
        assert Fraction(t['floor'])==Fraction(1,10**10)
        assert len(t['line'])==66 and t['den']==2**120
        a=run('upper/verify.py','upper/certificate.json')
        assert 'PASS 55377/250000 blocks 105 pieces 280 max 558' in a
        b=run('upper/alternate.py','upper/certificate.json')
        for label in ('multiplier','P exact'):
            get=lambda s:re.findall('^'+label+' SHA256 ([0-9a-f]{64})$',s,re.M)
            assert len(get(a))==1 and get(a)==get(b)
        assert b.count('two orderings PASS 175590')==9
        print('Matching residual and multiplier. Exact checks passed.')
    if mode in ('all','quick','search'):run('screen.py')
    if mode in ('all','search'):run('exterior.py')
    print('Completed mode',mode)
if __name__=='__main__':main()
