"""Verify every released input at q3; a parallel shard can be selected by standard slice syntax."""
from quotient import np,here,sys,time
from certify import verify
from contextlib import redirect_stdout
from io import StringIO
def cases(r):
    for i in np.argsort(r[:,24]):
        gap=r[i,24]
        yield int(i),'.%012d'%(500000000000-max(0,int(gap*1e12)-2))
if __name__=='__main__':
    data=np.load(here/'quotient.npz',allow_pickle=False)
    r,U=data['rows'],data['U']
    assert r.shape==(144,33) and U.shape==(144,3,2,64)
    first,step=map(int,sys.argv[1:] or [0,1])
    assert 0<=first<step
    stages=list(cases(r))[first::step]
    t=time.monotonic()
    for i,b in stages:
        with redirect_stdout(StringIO()) as out:verify(U[i,2,0],b)
        print(i,b,out.getvalue().strip(),round(time.monotonic()-t,3),flush=True)
    print('PASS all-W interval tests',len(stages))
