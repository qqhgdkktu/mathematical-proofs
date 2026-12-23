"""Fixed-state bounds for the exact dyadic entries, without renormalizing in float."""
from pathlib import Path
import numpy as np
from certify import verify
import sys,time
if not __debug__: raise RuntimeError("Enable assertions")
start=time.monotonic()
tasks=[]
lifts='--lifts' in sys.argv
if lifts:
    data=np.load(Path(__file__).with_name('lifts.npz'),allow_pickle=False)
    assert data['u'].shape==(42,3,64) and data['g'].shape==(42,3)
    for i,(u,f) in enumerate(zip(data['u'].reshape(-1,64),data['g'].ravel(),strict=True)):
        tasks.append((f,'lifts',i,u))
else:
    data=np.load(Path(__file__).with_name("rays.npz"),allow_pickle=False)
    assert data["u"].shape==(96,3,64) and data["rows"].shape==(96,3,6)
    for i,(u,row) in enumerate(zip(data['u'].reshape(-1,64),data['rows'].reshape(-1,6),strict=True)):
        tasks.append((row[0], 'rays',i,u))
tasks.sort(key=lambda t:t[:3])
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
import io, os
def audit(item):
    step,(gap,name,i,u)=item
    stream=io.StringIO()
    with redirect_stdout(stream):
        verify(u, ('0.5' if step<36 else '0.49999') if name=='lifts' else ('0.5' if step<8 else '0.49953'))
    return step,name,i,gap,stream.getvalue().strip()


def main():
    subset=tasks
    args=[x for x in sys.argv[1:] if x!='--lifts']
    if args==['--closest']:subset=tasks[:8]
    elif args:raise SystemExit('Expected no options or --closest')
    assert len(tasks)==(126 if lifts else 288)
    count=int(os.environ.get('C11_WORKERS','1'))
    assert 1<=count<=8
    with ProcessPoolExecutor(max_workers=count) as pool:
        for j,(step,name,i,gap,msg) in enumerate(pool.map(audit,enumerate(subset))):
            assert j==step
            print(step,name,i,'float',gap,'elapsed',round(time.monotonic()-start,2),msg,flush=True)
    assert j+1==len(subset)
    print('PASS',len(subset),'fixed inputs, all complex operators',flush=True)


if __name__=='__main__':main()
