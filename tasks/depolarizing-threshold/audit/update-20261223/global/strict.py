"""Interval verification of all seven individual rays with all complex W."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'radius'))
from pairs import *
from moments import states
if not __debug__:raise SystemExit('Enable assertions')
# A 32-dimensional residual bound. Entries use integer amplitudes as given.
def check(n,amp):
    d=32
    u=M(d,1,[amp.get(j,0) for j in range(d)])
    C=mat(np.column_stack([col(phi(M(d,1,e)*T(u))).entries() for e in eye(d).tolist()]))
    rho=phi(u*T(u))
    N=(T(u)*u)[0,0]
    assert all(v.contains(0) for v in (C*u-col(rho)).entries())
    l,P=np.linalg.eigh(np.array(rho.tolist(),float))
    B=np.array(C.tolist(),float).T.reshape(d,d,d)
    X=P@((P.T@B@P)/(l[:,None]+l[None,:]))@P.T
    Y=mat(X.reshape(d,-1).T)
    E=C-mat(np.column_stack([col(rho*mat(w)+mat(w)*rho).entries() for w in X]))
    L=T(C)*Y+T(Y)*E+T(E)*E/(2*h**5*N)-u*T(u)/(2*N)
    assert pd(R('.49997')*eye(d)-L)
    print('PASS ray',n,'R < .49997, all W')
if __name__=='__main__':
    for i,x in enumerate(states):check(i+1,x)
