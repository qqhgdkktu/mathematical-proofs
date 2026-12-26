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
    assert 'blocks 84 pieces 224 max 558' in a
    assert b.count('two orderings PASS 175590')==6
    for name in ['P exact']:
        pattern='^'+name+' SHA256 ([a-f0-9]{64})$'
        x,y=[re.findall(pattern,d,re.M) for d in (a,b)]
        assert x==y and len(x)==1
    print('PASS matching exact remainders')
def integrity():
    count=0
    for row in (root/'SHA256SUMS').read_text().splitlines():
        code,name=row.split('  ',1)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==code,name
        count+=1
    print('PASS SHA256',count,'files')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['hash','quick','sparse','five','six','full'])
    mode=parser.parse_args().mode
    if mode in ('hash','full'):integrity()
    if mode in ('quick','full'):
        for name in ['w3','sectors','four','alg/ghz','alg/control','alg/modular','test/verify','test/strict5','test/direct','rank']:
            run(name+'.py')
        run('six/check.py','--logs')
        compare(*[(root/'logs'/(x+'.log')).read_text() for x in ('weight','alternate')])
    if mode in ('sparse','full'):
        run('w3.py')
        run('tri.py')
        run('audit_tri.py','tri.py','12/17','--polarize')
    if mode in ('five','full'):
        compare(*[run('weights/'+x+'.py','W1.json.gz') for x in ('verify','alternate')])
        run('rank.py')
    if mode in ('six','full'):
        assert 'PASS all-W interval tests 144' in run('six/interval.py')
        assert 'PASS five closed balls' in run('six/radius.py')
    print('PASS',mode)
