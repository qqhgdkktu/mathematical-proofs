"""Recheck the three extra profile rank certificates and then all their point lists.

Use the original ctpairing/verify.py from rStation 263 v1, unchanged.
"""
from pathlib import Path
import hashlib
import json
import sys
import subprocess
from fractions import Fraction
import five

assert __debug__
CASES = {
    'S2717': ((181,), (109,367)),
    'S3820': ((37,), (103,179)),
    'S3206': ((61,197), (71,241))
}
if __name__ == '__main__':
    rows=five.inputs(sys.argv[1])
    verifier=Path(sys.argv[2]).resolve()
    assert hashlib.sha256(verifier.read_bytes()).hexdigest()=='86cd69d57351619399e7e7d87c503874830f88cf066a9061e80d1f2f829b8e64'
    five.CASES.update(CASES)
    for k in CASES:
        path=Path(__file__).parent/'ranks'/(k+'.json')
        cert=json.loads(path.read_text())
        assert tuple(map(Fraction,cert['curve']['sextuple']))==rows[k]
        conclusion=cert['conclusion']
        assert conclusion['rank_upper']==1 and conclusion['ct_rank']==2
        assert conclusion['dim_selmer']==7 and conclusion['dim_j2']==4
        result=subprocess.run([sys.executable,'-B',str(verifier),str(path)],check=True,text=True,capture_output=True)
        assert 'PASS status=RANK_ONE ct_rank=2 rank_upper=1' in result.stdout
        print(k,result.stdout.splitlines()[-1].split('utc=')[0].strip(),flush=True)
        five.verify(k,rows[k])
