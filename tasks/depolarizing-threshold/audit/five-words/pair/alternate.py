"""Second exact contraction of all 1510028 coefficients, compared to the C++ kernel.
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
    # Rectangular array indexed by an unordered pair and an unordered triple.
    # Lexicographic enumeration, reverse lexicographic choice of transpose.
    def part(n):
        L=list(it.combinations_with_replacement(range(42),n))
        lookup={v:j for j,v in enumerate(L)}
        tau=[tuple(sorted(int(tr[k]) for k in v)) for v in L]
        mate=np.array([lookup[v] for v in tau])
        orient=np.array([(w[::-1]>v[::-1])-(w[::-1]<v[::-1]) for w,v in zip(L,tau)])
        flags=[]
        for side in [1,2]:
            aa=np.array([all(scalar[labels[i][0]][labels[i][side]] for i in v) for v in L])
            bb=np.array([sum(odd[labels[i][0]][labels[i][side]] for i in v)%2 for v in L])
            flags.append((aa,bb))
        return L,lookup,mate,orient,flags
    A,B=part(2),part(3)
    take=(A[3][:,None]<0)|((A[3][:,None]==0)&(B[3]<=0))
    for (a,b),(c,d) in zip(A[4],B[4],strict=True):
        take &= ~(a[:,None]&c) & (b[:,None]==d)
    u,v=take.nonzero()
    lut=np.full(take.shape,-1,np.int32)
    lut[u,v]=lut[A[2][u],B[2][v]]=np.arange(len(u))
    assert np.array_equal(np.column_stack([np.array(B[0])[v],np.array(A[0])[u]]),tables()[0])
    return A,B,lut,u,v
def matrix(G,part):
    # Literal tensor products on 42 letters, followed by collection on multisets.
    terms=[tuple((k,u) for k,u in enumerate(row) if u) for row in G]
    ix=[];values=[];ptr=[0]
    for w in part[0]:
        collected={}
        for choice in it.product(*(terms[k] for k in w)):
            ids,z=zip(*choice)
            j=part[1][tuple(sorted(ids))]
            collected[j]=collected.get(j,0)+math.prod(z)
        for j,c in collected.items():
            if c:
                ix.append(j);values.append(c)
        assert len(ix)>ptr[-1]
        ptr.append(len(ix))
    return np.array(ptr),np.array(ix,np.int32),np.array(values,dtype=object)
def alt(G,x):
    A,B,lut,u,v=alternate_table()
    p,j,c=matrix(G,A);q,k,d=matrix(G,B)
    # First transform the pair at fixed triple. Keep arbitrary precision
    # integers throughout, and compute only needed triple rows.
    x=np.append(x,np.array([0],object))
    out=np.empty(len(u),object)
    ends=np.searchsorted(u,np.arange(len(A[0])+1))
    for row in range(len(A[0])):
        left,right=ends[row:row+2]
        if right==left:continue
        vs=v[left:right]
        y=0
        for t in range(p[row],p[row+1]):
            y=y+c[t]*x[lut[j[t]]]
        starts=q[vs];sizes=q[vs+1]-starts
        base=np.cumsum(sizes)-sizes
        idx=np.arange(base[-1]+sizes[-1])+np.repeat(starts-base,sizes)
        out[left:right]=np.add.reduceat(y[k[idx]]*d[idx],base)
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
    # Independent formula in matrix units. The block at F,G is F^dag G - G F^dag.
    units=[np.outer(a,b) for a,b in it.product(I,repeat=2)]
    J5=kron(I,J,I,I,I)
    R=np.array([[np.array_equal([a,b],[d,c]) for c,d in it.product(range(2),repeat=2)]
                     for a,b in it.product(range(2),repeat=2)],int)*2-np.eye(4,dtype=int)
    unit=np.eye(2,dtype=int).ravel()
    S=np.outer(unit,unit)
    T=2*np.eye(4,dtype=int)-S
    W=np.block([[x.T@y-y@x.T for y in units] for x in units])
    d=math.lcm(*(x.denominator for x in r))
    k=sum(int(w*d)*z for w,z in zip(r[:3],[kron(T,I,I,I),2*kron(W,I,I),2*kron(W,R)],strict=True))
    enc,h0=encode(J5@np.stack([kron(S,I,I,I),k,int(r[3]*d)*kron(T,I,I,I)])@J5.T)
    words=tables()[0]
    out=sum(np.prod([enc[words[:,j],0 if i!=j else 1 if j<3 else 2] for j in range(5)],axis=0) for i in range(5))
    a,b=coefficient(q,r)
    assert np.array_equal(a*d*(2*h0)**5,b*out)
    print("Local commutator and all five placements PASS",flush=True)
    return a,b
if __name__=='__main__':
    start=time.time()
    mutations()
    verify.apply=audited
    verify.coefficient=inclusion
    q,X,m,r,lam,floor=data(sys.argv[1])
    local_paulis(q)
    p,d=remainder(q,X,m,r,lam,floor)
    log("P exact SHA256", hashlib.sha256(json.dumps(p.tolist()).encode()).hexdigest())
