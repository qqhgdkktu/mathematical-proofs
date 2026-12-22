from multiplier import *
import algebra as alg
import ctypes as ct
@lru_cache(None)
def lut(inp):
    vec=np.full(14**5,-1,np.int32)
    for k,w in enumerate(alg.uwords() if inp else alg.words()):
        for a,b,c,d,e in set(it.permutations(w)):
            vec[(((a*14+b)*14+c)*14+d)*14+e]=k
    return vec
def table(q,inp):
    D=alg.generators(swap)/4.
    if inp:D=np.concatenate([alg.inputs(swap),np.zeros((9,32,32))])
    if q is None:
        return tiny(D.reshape(1,14,-1)@B.reshape(42,-1).T), np.array([1.])
    H=(target(q)@B.reshape(42,-1)).reshape(4,32,32)
    G=(H[:,None]@D).reshape(4,14,-1)
    return tiny(G@B.reshape(42,-1).T),np.array(factors)
def build(C,q,inp=False):
    y,c=table(q,inp)
    h=np.ascontiguousarray([C.tup,tr[C.tup]],np.int32)
    n=h.shape[1];m=30_000_000
    indptr=np.empty(n+1,np.int32);indices=np.empty(m,np.int32);out=np.empty(m)
    fun=ct.CDLL('./linear.so').run
    def ptr(x):
        assert x.flags.c_contiguous
        return ct.c_void_p(x.ctypes.data)
    l=fun(n,ptr(h),ptr(lut(inp)),ptr(y),ptr(c),len(c),ptr(indptr),ptr(indices),ptr(out),m)
    assert l>=0,l
    A=sp.csr_matrix((out[:l],indices[:l],indptr),shape=(n,len(alg.uwords() if inp else alg.words())))
    L=C.MT@A.multiply(C.weights[:,None]).tocsr()
    e=np.eye(1,126)[0] if inp else np.array([max(w)<4 for w in alg.words()],float)
    goal=C.I if q is None else C.target(q)
    assert np.linalg.norm(L@e-goal)<1e-8
    return L.tocsr()

def matrices(C,q):
    a=build(C,q,True)
    b=build(C,None,True)
    return a,b
