"""Local equivariant maps on W and the two spare copies. All matrices integral."""
import numpy as np
from itertools import combinations_with_replacement
def generators(swap):
    I=np.eye(32,dtype=int)
    W=swap(0,1)
    S=swap(3,4)
    T=2*swap(0,3)-I
    P=[(I+a*W)@(I+b*S) for a in [-1,1] for b in [-1,1]]
    # P0:00, P1:01, P2:10, P3:11
    Q=P+[P[a]@T@P[b]//4 for a,b in [(0,3),(3,0),(1,2),(2,1),(1,3),(3,1),(2,3),(3,2),(3,3)]]
    Q.append(P[3]@swap(0,3)@swap(1,4))
    return np.array(Q)
io=[(i,i) for i in range(4)]+[(0,3),(3,0),(1,2),(2,1),(1,3),(3,1),(2,3),(3,2),(3,3),(3,3)]
def allowed(w):
    return all(sum((io[k][d]&1)==0 for k in w)%2==0 and any(io[k][d]>=2 for k in w) for d in [0,1])
def words():
    return [w for w in combinations_with_replacement(range(14),5) if allowed(w)]
def inputs(swap):
    I=np.eye(32,dtype=int)
    a=swap(2,3)
    b=swap(3,4)
    return np.array([I,a,b,swap(2,4),a@b])
def uwords():
    return list(combinations_with_replacement(range(5),5))
