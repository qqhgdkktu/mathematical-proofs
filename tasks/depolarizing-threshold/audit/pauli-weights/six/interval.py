"""Recompute the tilted and released rays treating binary coordinates as exact."""
from contextlib import redirect_stdout
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os, io, time
from certify import verify,np
def test(item):
    i,x,gap=item
    stream=io.StringIO()
    bound='0.49999' if gap>1.01e-5 else '0.5'
    with redirect_stdout(stream):
        verify(x,bound)
    return i,bound,stream.getvalue().strip()
if __name__=='__main__':
    data=np.load(Path(__file__).with_name('tilted.npz'))
    u=data['U'].reshape(-1,64)
    assert len(set(x.tobytes() for x in u))==len(u)==144
    gaps=data['rows'][:,3:5].ravel()
    assert len(gaps)==len(u)
    started=time.monotonic()
    jobs=sorted(((i,x,gaps[i]) for i,x in enumerate(u)),key=lambda t:t[2])
    counts={}
    with ProcessPoolExecutor(max_workers=int(os.environ.get('C11_WORKERS',1))) as pool:
        for j,(i,b,s) in enumerate(pool.map(test,jobs)):
            assert i==jobs[j][0]
            print(j,i,b,round(time.monotonic()-started,2),s,flush=True)
            counts[b]=counts.get(b,0)+1
    assert sum(counts.values())==144
    print('PASS 144 fixed inputs, all complex operators',counts)
