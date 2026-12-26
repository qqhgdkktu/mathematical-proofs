"""Interval verification of all archived rays. Run from this directory."""
from certify import verify,np
import time,io,contextlib
from collections import Counter
if not __debug__: raise RuntimeError('Assertions required')
def bound(i,j):
    if j==0:return ('0.499866','0.499','0.498555')[i%3]
    return '.5'
if __name__=='__main__':
    a=np.load('barrier.npz',allow_pickle=False)
    assert a['U'].shape==(48,2,64)
    t0=time.monotonic();counts=Counter()
    for j in [0,1]:
        for i in np.argsort(a['rows'][:,2+2*j]):
            x=a['U'][i,j]
            b=bound(i,j)
            with contextlib.redirect_stdout(io.StringIO()) as out:verify(x,b)
            print(i,j,b,round(time.monotonic()-t0,3),out.getvalue().strip(),flush=True)
            counts[b]+=1
    print('PASS 96 interval tests',counts)
