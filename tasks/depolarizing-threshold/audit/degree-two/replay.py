"""Replay only the proof. Numerical discovery and a C++ compiler are unnecessary."""
import sys, subprocess, os, platform
from pathlib import Path
if not __debug__: raise RuntimeError("Assertions are required")
if __name__=="__main__":
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",
             OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    import numpy, scipy, flint
    print("Python",platform.python_version(),"numpy",numpy.__version__,"scipy",scipy.__version__,
          "python-flint",flint.__version__,flush=True)
    for name in ['identity','psd','pauli','plain','rigidity','controls']:
        print('Checking',name,flush=True)
        subprocess.run([sys.executable,'-Bu',name+'.py'],cwd=Path(__file__).resolve().parent,
                       env=env,check=True)
    print('PASS degree-two endpoint and pair stability checks')
