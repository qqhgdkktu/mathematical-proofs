"""Verification does not run the optimizer. 'logs' compares archived checks only."""
from pathlib import Path
from fractions import Fraction as F
import gzip, json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
if not __debug__: raise RuntimeError("Enable assertions")
base=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MKL_NUM_THREADS='1')
expected={
    'E1': (1,'0.02', '0.00012001','0.006'),
    'E2': (2,'0.25', '0.00012001','0.00048'),
    'E3': (3,'2',    '0.00013801','0.000069'),
    'W1': (-1,'0.00031','0.00014001','0.45'),
    'W2': (-2,'0.0025', '0.00010251','0.041'),
    'W3': (-3,'0.005',  '0.00010251','0.0205'),
}
def command(*args):
    return subprocess.run([sys.executable,'-Bu',*args],cwd=base,env=env,
                          text=True,stdout=subprocess.PIPE,check=True).stdout
def test_case(name,archived=False):
    r,lam,floor,required=expected[name]
    file='check/'+name+'.json.gz'
    with gzip.open(base/file,'rt') as fp:
        data=json.load(fp)
    assert F(data['q'])==F('0.2213922215771')
    assert (data['order'],F(data['lam']),F(data['floor']))==(r,F(lam),F(floor))
    err=F('2.5e-14')*(50+(1600*F(lam) if r>0 else 0))
    assert F(floor)-err>F(lam)*F(required)
    def get(label):
        if archived:
            suffix=name.lstrip('E')
            return (base/'logs'/(label+suffix+'.log')).read_text()
        return command('check/'+label+'.py',file)
    first,second=map(get,['verify','alternate'])
    assert 'PASS 2213922215771/10000000000000 blocks 84 pieces 224 max 558' in first
    assert f'order {r} factor {F(lam)} floor {F(floor)}' in first
    assert second.count('two orderings PASS 175590')==6
    assert 'Local Pauli reconstruction PASS' in second and 'indefinite tests rejected' in second
    def digest(s):
        (h,)=re.findall(r'^P exact SHA256 ([0-9a-f]{64})$',s,re.M)
        return h
    assert digest(first)==digest(second)
    print(name, 'PASS',digest(first),flush=True)
def test_degree(archived):
    with gzip.open(base/'check'/'degree.json.gz','rt') as fp:
        data=json.load(fp)
    q,b=F(data['q']),F(data['floor'])
    # q_L=3/4(1-1/sqrt(2)) is bracketed by the unique zero of 1-2(1-4q/3)^2.
    gap={F('.21967'):F('8.59e-8'),F('.21966992'):F('5.89e-9')}[q]
    single=lambda x: 1-2*(1-4*x/3)**2
    assert single(q-gap)<0<single(q) and b>0 and data['weights']==[1,2]
    if archived:
        a,c=[(base/'logs'/fn).read_text() for fn in ('degree.log','degree-alt.log')]
    else:
        a=command('check/degree.py')
        c=command('check/degree.py','--alternate')
    proof=f'PASS degree 1,2 q {q} floor {b} dimension 1774080 sectors 21 nonempty 15 blocks 60 pieces 176 max 176'
    assert proof in a and proof in c
    assert c.count('two orderings PASS 175590')==6
    assert 'Local Pauli reconstruction PASS' in c and 'indefinite tests rejected' in c
    h=lambda s:re.findall(r'^P exact SHA256 ([0-9a-f]{64})$',s,re.M)
    assert len(h(a))==1 and h(a)==h(c)
    print(proof,'gap below',gap,h(a)[0],flush=True)

def main():
    args=sys.argv[1:] or ['quick']
    for arg in args:
        if arg=='quick':
            for job in [('objection.py',),('phases.py',),('contraction.py',),('transfer.py',),('six/control.py',),('six/tilt.py','--check')]:
                print(command(*job).strip(),flush=True)
        elif arg in ('five','logs'):
            if arg=='logs':print('Comparing archived logs only')
            with ThreadPoolExecutor(max_workers=int(os.environ.get('C11_WORKERS',1))) as pool:
                list(pool.map(lambda name:test_case(name,arg=='logs'),expected))
            if arg=='logs':test_degree(True)
        elif arg=='diversity':
            print(command('six/diversity.py').strip(),flush=True)
        elif arg=='degree':test_degree(False)
        elif arg=='six':
            out=command('six/interval.py')
            assert "PASS 144 fixed inputs, all complex operators" in out
            print(out.splitlines()[-1],flush=True)
        elif arg in expected:test_case(arg)
        else:raise SystemExit('Expected quick, five, degree, six, diversity, logs or a certificate name')
if __name__=='__main__':main()
