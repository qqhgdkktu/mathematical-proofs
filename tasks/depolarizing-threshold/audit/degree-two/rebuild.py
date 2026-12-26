"""Optional rediscovery, followed by exact verification. No writes in the source tree."""
from pathlib import Path
import tempfile, os, sys, shutil, subprocess, gzip
base=Path(__file__).resolve().parent
steps="""build5
gamma
pairface
pairdual .00005 400 du2 none 0
reduce
fullsolve .0001 400 du3 none 0
gauges
pivot first
comb first
sel
choose
glue
rankpair
make_leak"""
if __name__=="__main__":
    env=dict(os.environ,PRICE="0",OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",
             OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    for key in ("WARM","WT"): env.pop(key,None)
    with tempfile.TemporaryDirectory() as work:
        root=Path(work)
        for f in (base/'search').iterdir():
            if f.suffix in ('.py','.cpp'): shutil.copyfile(f,root/f.name)
        def run(script,*args):
            print("Running",script,*args,flush=True)
            subprocess.run([sys.executable,'-Bu',script+'.py',*args],cwd=root,env=env,check=True)
        for step in steps.splitlines(): run(*step.split())
        for name in ['certificate.json.gz','pair.json']:
            def read(folder):
                data=(folder/name).read_bytes()
                return gzip.decompress(data) if name.endswith('.gz') else data
            print(name,'identical uncompressed bytes:',read(root)==read(base),flush=True)
        for f in base.glob('*.py'):
            if f.name!='rebuild.py': shutil.copyfile(f,root/f.name)
        run('replay')
