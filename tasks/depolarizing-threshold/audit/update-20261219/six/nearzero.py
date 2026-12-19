"""Interval audit of all saved negative double-precision scores on six sites."""
from review import saved
import certify
from certify import np,verify,time
if not __debug__:raise SystemExit('Assertions required')
A,U=saved()
ids=np.flatnonzero(np.min(A[:,[5,9]],axis=1)<0)
assert len(ids)>0
print('negative in either score',len(ids),ids,flush=True)
start=time.time()
for i in ids:
    print('row',i,'estimate',A[i,[5,9]].min(),'elapsed',round(time.time()-start,2),flush=True)
    verify(U[i],'.5')
print('ALL NEGATIVE FLOAT SCORES EXCLUDED',len(ids),flush=True)
