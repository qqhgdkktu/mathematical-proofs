"""Reproduce the 23 December finite checks. No previous checkout required."""
from pathlib import Path
import sys, subprocess, os, hashlib
if not __debug__: raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",
         OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
env.pop('PYTHONPATH',None)
def run(where,file,*args):
    print('>>>',where,file,*args,flush=True)
    subprocess.run([sys.executable,'-Bu',file,*args],cwd=root/where,env=env,check=True)
def hashes(where):
    folder=root/where
    for line in (folder/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ',1)
        assert hashlib.sha256((folder/f).read_bytes()).hexdigest()==h,f
    print('PASS checksums',where,flush=True)
def four():
    hashes('four/endpoint')
    run('four/endpoint','check.py')
    run('four','swap_rank.py','endpoint')
    run('four','support.py')
def critical():
    for name in ['verify','rate','multi','cross','cubic']:
        run('critical',name+'.py')
def five():
    run('five','check.py')
def normal():
    run('normal','strong.py','.000547','.00196','.00284')
    run('normal','cross.py')
    run('normal','bounds.py')
    run('critical','cuts.py')
def six():
    run('six','search.py','--check')
    run('six','search.py','--all','--check')
def enclose():
    run('six','enclose.py')
def rebuild():
    run('five/proposal','rebuild.py')
if __name__=='__main__':
    stages=dict(four=four,critical=critical,five=five,normal=normal,six=six,
                enclose=enclose,rebuild=rebuild,hashes=lambda:hashes('.'))
    for stage in sys.argv[1:] or ['four','critical','five','normal','six']:
        if stage not in stages:raise SystemExit('Choose from '+str(list(stages)))
        stages[stage]()
        print('PASS stage',stage,flush=True)
    print("All requested checks passed.")
