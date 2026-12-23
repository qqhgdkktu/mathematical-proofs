"""Fixed-state bounds for the exact dyadic entries, without renormalizing in float."""
from pathlib import Path
import numpy as np
from certify import verify
import sys,time
if not __debug__: raise RuntimeError("Enable assertions")
start=time.monotonic()
tasks=[]
for path in ('states','all'):
    data=np.load(Path(__file__).with_name(path+'.npz'),allow_pickle=False)
    assert data['u'].shape==(160,64)
    for i,(u,row) in enumerate(zip(data['u'],data['rows'],strict=True)):
        tasks.append((row[2],path,i,u))
tasks.sort(key=lambda t:t[:3])
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
import io, os
def audit(item):
    step,(gap,name,i,u)=item
    stream=io.StringIO()
    with redirect_stdout(stream):
        verify(u,'0.5' if step<7 else '0.49985')
    return step,name,i,gap,stream.getvalue().strip()


def main():
    subset=tasks
    if sys.argv[1:]==['--closest']:subset=tasks[:7]
    elif sys.argv[1:]:raise SystemExit('Expected no options or --closest')
    assert len(tasks)==320
    count=int(os.environ.get('C11_WORKERS','1'))
    assert 1<=count<=8
    with ProcessPoolExecutor(max_workers=count) as pool:
        for j,(step,name,i,gap,msg) in enumerate(pool.map(audit,enumerate(subset))):
            assert j==step
            print(step,name,i,'float',gap,'elapsed',round(time.monotonic()-start,2),msg,flush=True)
    assert j+1==len(subset)
    print('PASS',len(subset),'fixed inputs, all complex operators',flush=True)


if __name__=='__main__':main()
