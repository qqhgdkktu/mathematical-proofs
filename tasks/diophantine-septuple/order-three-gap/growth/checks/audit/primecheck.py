from pathlib import Path
import math,json
import numpy as np
for j in [9,-9]:
    D=json.loads(Path('data'+str(j)+'.json').read_text())
    fs=D['forms'];a,b=D['classes']
    assert [(-1)**(len(f)-1)*u for f,u in zip(fs,a)]==b
    assert all(x>0 for x in a)
    # Check that every odd degree has the same character for nonzero
    # evaluations, by testing all its products with a first nonzero one.
    forced=[];exceptions=[]
    for p in range(3,10001,2):
        if any(p%d==0 for d in range(2,math.isqrt(p)+1)):continue
        sq=np.zeros(p,dtype=bool)
        x=np.arange(p,dtype=np.int64)
        sq[x*x%p]=True
        odd=np.zeros(p,dtype=np.int64)
        for f,v0 in zip(fs,a):
            v=0
            for z in reversed(f):v=(v*x+(z%p))%p
            v=(v*(v0%p))%p
            if len(f)%2:
                ok=sq[v]
            else:
                ok=sq[odd*v%p]
                odd=np.where(odd==0,v,odd)
            x=x[ok];odd=odd[ok]
            if not len(x):break
        (exceptions if len(x) else forced).append(p)
    print(j,len(forced),len(str(math.prod(forced))),exceptions,flush=True)
    assert (len(forced),len(str(math.prod(forced))))==((1219,4265) if j==9 else (1220,4269))
