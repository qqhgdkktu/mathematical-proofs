"""Direct driver with traceback locations for rows where the upstream CLI failed.

The optional --gmp changes only the exact rational backend inside LLL Gram reduction.
"""
import json
from pathlib import Path
import sys
import tarfile
import tempfile
import traceback
import types

def use_gmp():
    import gmpy2
    from ctpairing import arith,covers
    original=arith.lll_gram
    gmp=types.FunctionType(original.__code__,dict(original.__globals__,Q=gmpy2.mpq),original.__name__)
    def gram(values,delta=original.__defaults__[0]):
        return [list(map(int,r)) for r in gmp(values,gmpy2.mpq(delta))]
    arith.lll_gram=covers.lll_gram=gram

def run(sup,sid):
    from ctpairing import certify,curve,descent,matrix,torsion
    row,=[r for r in json.loads((sup/'rows.json').read_text())['rows'] if r['id']==sid]
    C=curve.CurveModel.from_sextuple(row['entries'])
    T=torsion.compute_torsion_data(C)
    S=descent.compute_selmer(C,seed=1)
    assert S.complete and S.dim==7
    try:
        pairing=matrix.compute_pairing_matrix(C,T,S)
    except Exception as exc:
        frames=[(Path(x.filename).name,x.lineno,x.name) for x in traceback.extract_tb(exc.__traceback__)]
        print(sid,'failed',type(exc).__name__,frames,flush=True)
        return False
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        path=Path(temp)/(sid+'_cert.json')
        cert,comp=certify.write_certificate(pairing,path,seed=1)
        with tarfile.open(sup/'evidence/certificates.tar.xz','r:xz') as t:
            ref=json.load(t.extractfile(cert.name))
            refcomp=t.extractfile(comp.name).read()
        data=json.loads(cert.read_text())
        diff=[k for k in ref if k!='environment' and ref[k]!=data[k]]
        ok=(not diff and refcomp==comp.read_bytes())
        print(sid,pairing.status,'identical_except_environment',ok,'summary_differences',diff,flush=True)
        return ok

if __name__=='__main__':
    sup=Path(sys.argv[1]).resolve()
    sys.path.insert(0,str(sup/'ctpairing'))
    if '--gmp' in sys.argv:
        use_gmp()
    print('GMP for LLL', '--gmp' in sys.argv)
    success=[run(sup,sid) for sid in sys.argv[2:] if sid.startswith('S')]
    sys.exit(0 if success and all(success) else 1)
