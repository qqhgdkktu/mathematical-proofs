"""Finite tests for the five-qubit radius, new endpoint bound and six-qubit examples."""
import os,sys,hashlib,subprocess,tempfile,shutil
from pathlib import Path
if not __debug__:raise SystemExit("Never use -O for these checks")
root=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1')
env.pop('PYTHONPATH',None)
def run(file,*args):
    print('>>>',file,*args,flush=True)
    subprocess.run([sys.executable,'-Bu',Path(file).name,*args],cwd=(root/file).parent,env=env,check=True)
def hashes():
    entries=(root/'SHA256SUMS').read_text().splitlines()
    for line in entries:
        h,f=line.split('  ',1)
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    print('Verified',len(entries),'SHA-256 hashes')
def radius():
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'angles'
        subprocess.run([env.get('CXX','c++'),'-O3','-std=c++17',root/'radius/angles.cpp','-o',exe],check=True)
        for args in [['--self-test'],[]]:subprocess.run([exe,*args],check=True)
    for name in ['parity','pairs','constants','cross','weighted']:run('radius/'+name+'.py')
def global5():
    run('global/moments.py')
    run('global/strict.py')
def six():
    run('six/seek.py','--check')
    run('six/lift.py','--check')
def intervals():
    run('six/enclose.py')
    run('six/enclose.py','--lifts')
def joint():
    # Exploratory attempt, never a proof. Regenerate start without writing into this tree.
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/'proposal'
        shutil.copytree(root/'five/proposal',p)
        for args in [('build5.py',),('gamma.py',),('repair.py','seed','zero','2e-9','1020','.221494011'),
                  ('repair.py','zero','m49395','2e-9','500','.22149395'),
                  ('repair.py','m49395','m49397','3e-9','350','.22149397'),
                  ('repair.py','m49397','m49396','2.5e-9','380','.22149396'),
                  ('joint.py','m49396','275')]:
            subprocess.run([sys.executable,'-Bu',*args],cwd=p,check=True,env=dict(env,PRICE='0',REPAIR='1,1,1,1,1'))
if __name__=='__main__':
    tests={'hashes':hashes,'radius':radius,'moments':global5,'five':lambda:run('five/check.py'),
          'six':six,'intervals':intervals,'rebuild':lambda:run('five/proposal/rebuild.py'),
          'basis':lambda:run('basis/replay.py','hashes','four','critical','five','normal'),
          'joint':joint}
    for t in (sys.argv[1:] or ['radius','moments','six','five']):
        if t not in tests:raise SystemExit('Choose from '+str(list(tests)))
        tests[t]()
        print('DONE',t,flush=True)
    print("All requested commands completed.")
