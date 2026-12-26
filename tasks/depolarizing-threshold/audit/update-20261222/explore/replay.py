"""Reproduce an exploratory run in a temporary directory. Not a proof."""
from pathlib import Path
import argparse, os, shutil, subprocess, sys, tempfile
if not __debug__:raise RuntimeError('Assertions required')
runs = {
    'r460':('follow.py','.22146','m495',650,'5e-9','.04','1,1,1,1,1'),
    'w465':('follow.py','.221465','md490',980,'5e-9','.15','20,5,2,1,.6'),
    't486':('full.py','.221486','md490',850,'5e-9','.04','5,2.5,1.6,1,.9'),
    'u492':('full.py','.221492','m495',1150,'4e-9','.015','1,1,1,1,1'),
}
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('run',choices=runs)
p.add_argument('--steps',type=int,help='override iteration limit for a short test')
opt=p.parse_args()
prog,q,seed,n,eps,reg,weights=runs[opt.run]
n=opt.steps if opt.steps is not None else n
if n<0:p.error('step count must be nonnegative')
src=Path(__file__).resolve().parent
env=os.environ.copy()
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    env[key]='1'
env.update(PRICE='1/1000000',REPAIR=weights)
with tempfile.TemporaryDirectory() as d:
    dest=Path(d)/'experiment'
    shutil.copytree(src.parent/'five/proposal',dest)
    shutil.copytree(src,dest,dirs_exist_ok=True)
    def run(*cmd):subprocess.run(cmd,cwd=dest,env=env,check=True)
    for script in ('build5.py','gamma.py'):
        run(sys.executable,'-B',script)
    run(env.get('CXX','c++'),'-std=c++17','-O3','-shared','-fPIC','linear.cpp','-o','linear.so')
    run(sys.executable,'-Bu',prog,q,seed,opt.run,str(n),eps,reg)
