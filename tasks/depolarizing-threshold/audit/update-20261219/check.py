"""Reproduce the exact and interval calculations in this note. Run without -O."""
from pathlib import Path
import hashlib,sys,subprocess,os,re,json
from fractions import Fraction
if not __debug__:raise SystemExit('Run without -O')
root=Path(__file__).resolve().parent
env=os.environ.copy()
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    env[key]='1'
def run(folder,cmd,end):
    print('Running',folder,cmd,flush=True)
    arg=[sys.executable,'-B',*cmd.split()]
    z=subprocess.run(arg,cwd=root/folder,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if z.returncode or end not in z.stdout:print(z.stdout);raise RuntimeError('failed '+cmd)
    print(z.stdout.splitlines()[-1],flush=True)
    return z.stdout
def digest(b):return hashlib.sha256(b).hexdigest()
def hashes():
    for line in (root/'SHA256SUMS').read_text().splitlines():
        h,path=line.split('  ',1)
        assert digest((root/path).read_bytes())==h,path
    print('Manifest OK',flush=True)
def upper():
    c=(root/'upper'/'certificate.json').read_bytes()
    assert digest(c)=='569808b8b969e952cdd09f435b2ba31de9af47152ed45757649a60522978b7a5'
    obj=json.loads(c)
    assert Fraction(obj['q'])==Fraction(221557,1000000)
    assert [Fraction(v)*10**13 for v in obj['line']]==[3064176124498,258970076369,-619482245584,-697195575297,-588624955876,-564004060471]
    p=run('upper','verify.py certificate.json','PASS 221557/1000000 blocks 84 pieces 224 max 558')
    a=run('upper','alternate.py certificate.json','direct subset sums and two Pauli projections PASS')
    assert 'Local Pauli reconstruction PASS' in a
    assert a.count('integer tensor power, two orderings PASS 175590')==6
    for log in (p,a):
        assert re.findall('P exact SHA256 ([a-f0-9]{64})',log)==['ed95792588b6aad8adf1cc3bc4a2acf705b158deafd448589c1e0d9af8560fac']
    print('BOTH EXACT CHECKS PASS',flush=True)
def local():
    run('local5','strong.py .00055 .00219 .00177','ALL NORMAL BLOCKS PASS')
    run('local5','reserve.py .00055 .00204 .00177 .00029','ALL NORMAL BLOCKS PASS')
    run('local5','margins.py','LOCAL FIVE MARGINS PASS')
    run('local5','cross.py','15 dense complex perturbations')
    result=run('six','direct.py','DIRECT CHECK PASS')
    assert 'RATE CHECK PASS' in result
def numerical():
    run('six','review.py','NUMERICAL REPLAY PASS')
    run('six','nearzero.py','ALL NEGATIVE FLOAT SCORES EXCLUDED 16')
if __name__=='__main__':
    items={'hashes':hashes,'upper':upper,'local':local,'numerical':numerical}
    for key in sys.argv[1:] or list(items):items[key]()
    print('Selected checks complete')
