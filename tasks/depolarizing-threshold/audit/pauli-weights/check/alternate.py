"""Second exact contraction of all 175590 coefficients, compared to the C++ kernel.
Use the same spin basis, evaluate on sorted multisets with memoization.
Also test the physical channel by signed Pauli conjugations.
"""
from verify import *
import verify
import hashlib
def local_paulis(q):
    ux=[I,E[1]+E[2],J,E[0]-E[3]]
    units=[np.outer(a,b).astype(object) for a,b in it.product(I,repeat=2)]
    n=q.numerator;r=q.denominator
    def phi(L):
        return 3*(r-n)*L+n*sum(A@L@A.T for A in ux[1:])
    def block(i,j):
        A=units[i];B=units[j]
        return [(3*r)*phi(A.T@B),(3*r)*phi(B@A.T),phi(A).T@phi(B),phi(B)@phi(A).T]
    H=np.array([[block(i,j) for j in range(4)] for i in range(4)]).transpose(2,0,3,1,4).reshape(4,8,8)
    m,d=localK(q)
    U=kron(I,J,I,I,I).astype(object)
    for x,y in zip(m,H,strict=True):
        M=(x@rawB.reshape(42,-1).astype(object)).reshape(32,32)
        assert np.array_equal((3*r)**2*M,d*U@np.kron(y,np.eye(4,dtype=int))@U.T)
    print('Local Pauli reconstruction PASS',flush=True)
@lru_cache(None)
def alternate_table():
    h=[]
    lookup={}
    transpose=tuple(map(int,tr))
    for w in it.combinations_with_replacement(range(42),5):
        if forbidden(w) or w in lookup:continue
        v=tuple(sorted(transpose[x] for x in w))
        h.append(min((v,w),key=lambda u:u[::-1]))
        lookup[w]=lookup[v]=-1
    h.sort()
    for i,w in enumerate(h):
        v=tuple(sorted(transpose[x] for x in w))
        lookup[w]=lookup[v]=i
    assert np.array_equal(np.array(h),tables()[0])
    return h,lookup
def alt(G,x):
    h,lookup=alternate_table()
    terms=[tuple((k,u) for k,u in enumerate(row) if u) for row in G]
    @lru_cache(360000)
    def f(t,r):
        a=t[-1]
        if len(t)==1:
            y=0
            for k,v in terms[a]:
                j=lookup.get(tuple(sorted(r+(k,))))
                if j is not None:y+=v*x[j]
            return y
        y=0
        for k,v in terms[a]:y+=v*f(t[:-1],tuple(sorted(r+(k,))))
        return y
    out=np.array([f(t,()) for t in h],object)
    f.cache_clear()
    return out
def audited(G,x):
    z=apply(G,x)
    y=alt(G,x)
    assert np.array_equal(y,z)
    log('integer tensor power, two orderings PASS',len(z),round(time.time()-start,1))
    return z
def mutations():
    for A in [np.array([[2,3],[3,1]],object),np.array([[1,0],[0,-1]],object)]:
        try:pd(A)
        except (AssertionError,np.linalg.LinAlgError):pass
        else:raise ArithmeticError('not positive')
    log('indefinite tests rejected')
def inclusion(q,r):
    if r<0:
        # Project onto the W-triplet at chosen sites and the singlet elsewhere.
        S=swap(0,1)
        A,d=encode(np.stack([np.eye(32,dtype=int)-S,np.eye(32,dtype=int)+S]))
        h=np.array(alternate_table()[0])
        out=np.zeros(len(h),object)
        for sites in it.combinations(range(5),-r):
            out+=np.prod([A[h[:,j],int(j in sites)] for j in range(5)],axis=0)
        a,b=coefficient(q,r)
        assert np.array_equal(a*(2*d)**5,b*out)
        return a,b
    # Independent conditional-expectation expression on subsets and Moebius inversion.
    (a,b,c,e),d=localK(q)
    h=np.array(alternate_table()[0])
    out=np.zeros(len(h),object)
    for j in range(r+1):
        for sites in it.combinations(range(5),j):
            ts=np.array([(a if k in sites else c)[h[:,k]] for k in range(5)])
            nz=np.flatnonzero((ts!=0).all(axis=0))
            out[nz]+=(-1)**(r-j)*math.comb(5-j,r-j)*np.prod(ts[:,nz],axis=0)
    assert np.array_equal(out,coefficient(q,r)[0])
    return out,d**5
if __name__=='__main__':
    start=time.time()
    mutations()
    verify.apply=audited
    verify.coefficient=inclusion
    q,X,m,r,lam,floor=data(sys.argv[1])
    local_paulis(q)
    p,d=remainder(q,X,m,r,lam,floor)
    log("P exact SHA256", hashlib.sha256(json.dumps(p.tolist()).encode()).hexdigest())
