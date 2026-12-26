"""Recompute the original six-site problem on all final rays and four intermediate rays."""
from walk import here,np,time
from certify import verify
import io, contextlib
if __name__=='__main__':
    A=np.load(here/'walk.npz',allow_pickle=False)
    r,pairs=A['rows'],A['U']
    assert r.shape==(64,20) and pairs.shape==(64,4,2,64)
    cases=[(int(i),3) for i in np.argsort(r[:,16])]
    for k in range(4): cases.append((k+4*int(np.argmin(r[k::4,12])),2))
    t=time.monotonic()
    for i,stage in cases:
        upper=500000000-max(0,int(1.e9*r[i,4+4*stage])-1)
        b='0.%09d'%upper
        with contextlib.redirect_stdout(io.StringIO()) as log:verify(pairs[i,stage,0],b)
        print(i,stage,b,log.getvalue().strip(),round(time.monotonic()-t,3),flush=True)
    print('PASS 64 final and 4 intermediate all-W interval tests')
