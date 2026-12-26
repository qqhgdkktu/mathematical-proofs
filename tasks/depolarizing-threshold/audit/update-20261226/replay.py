"""Reproduce the exact and numerical checks from this folder, without writing results."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import re
if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
    raise RuntimeError('Enable Python assertions')
root=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MKL_NUM_THREADS='1')
def run(path,*args):
    script=root/path
    print('Running',path,*args,flush=True)
    data=subprocess.run([sys.executable,'-B',script.name,*args],cwd=script.parent,env=env,
                        stdout=subprocess.PIPE,text=True)
    print(data.stdout,flush=True)
    data.check_returncode()
    return data.stdout
def compare(a,b):
    assert 'PASS 55373489/250000000 blocks 105 pieces 280 max 558' in a
    assert b.count('two orderings PASS 175590')==14
    for name in ['multiplier','P exact']:
        pattern='^'+name+' SHA256 ([a-f0-9]{64})$'
        x,y=[re.findall(pattern,d,re.M) for d in (a,b)]
        assert x==y and len(x)==1
    print('PASS matching multiplier and remainder')
def integrity():
    count=0
    for row in (root/'SHA256SUMS').read_text().splitlines():
        code,name=row.split('  ',1)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==code,name
        count+=1
    print('PASS SHA256',count,'files')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['hash','quick','five','six','full'])
    mode=parser.parse_args().mode
    if mode in ('hash','full'):integrity()
    if mode in ('quick','full'):
        run('relative.py')
        z=run('pencil/localz.py','5')
        assert '2da7716f251563a22427e627be176429e4d0cd5b03e97a9dfb032fe9082b4657' in z
        run('filter/local_filter.py')
        run('filter/controls.py')
        run('six/check.py')
        run('six/marginal.py')
        compare(*[(root/'logs'/(x+'.log')).read_text() for x in ('exact','alternate')])
    if mode in ('five','full'):
        run('pencil/pauli.py')
        compare(*[run('five/'+x+'.py','certificate.json') for x in ('verify','alternate')])
    if mode in ('six','full'):
        assert 'PASS 64 final and 4 intermediate' in run('six/certify_walk.py')
    print('PASS',mode)
