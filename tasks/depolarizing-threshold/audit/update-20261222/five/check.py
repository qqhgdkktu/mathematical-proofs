"""Run from this directory. No optimized Python (asserts are proof checks)."""
from pathlib import Path
import json,sys,subprocess,re,os
from fractions import Fraction
if not __debug__: raise RuntimeError('Assertions required')
base=Path(__file__).resolve().parent
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
def run(program):
    s=subprocess.run([sys.executable,'-B',f'upper/{program}.py','upper/certificate.json'],cwd=base,check=True,stdout=subprocess.PIPE,text=True).stdout
    print(s,flush=True)
    return s
if __name__=='__main__':
    data=json.loads((base/'upper/certificate.json').read_text())
    assert Fraction(data['q'])==Fraction(2214941,10000000)
    assert Fraction(data['floor'])==Fraction(1,10**10)
    assert len(data['line'])==105 and data['den']==2**120
    from transfer import verify
    from upper.keys import keys
    assert len(set(keys))==len(keys)==39
    for legs,s,j,k in keys:
        assert legs in ((0,3),(1,3),(3,4)) and 1<=s<=(2 if legs==(3,4) else 5)
        assert 1<=j<=5 and max(0,s+j-5)<=k<=min(s,j)
    assert Fraction(data["eta"])==Fraction(1,1000000)
    verify(Fraction(data["q"]),Fraction("55373519/250000000"),Fraction(data["eta"]))
    a=run('verify')
    assert "PASS 2214941/10000000 blocks 105 pieces 280 max 558" in a
    b=run('alternate')
    assert "Full transpose after compression PASS" in b
    assert b.count('two orderings PASS 175590')==14
    assert b.count('direct W-dependent swap sums PASS')==2
    assert 'Local Pauli reconstruction PASS' in b
    assert 'direct subset sums and two Pauli projections PASS' in b
    for part in ('P exact','multiplier'):
        hashes=lambda s:re.findall('^'+part+' SHA256 ([0-9a-f]{64})$',s,re.M)
        assert len(hashes(a))==1 and hashes(a)==hashes(b)
    print('Exact certificate and alternate contractions agree')
