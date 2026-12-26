from psd import *
from plain import inertia
def projector(path):
    d,y=json.loads(Path(path).read_text())
    assert type(d) is int and d>0 and len(y)==42**2 and all(type(t) is int for t in y)
    G=np.array(y,object).reshape(42,42)
    assert np.array_equal(G,G.T) and np.array_equal(G,G[np.ix_(tr,tr)])
    count=0
    for i,j in it.product(range(3),repeat=2):
        vs=list(it.product(range(sizes[i]),range(sizes[j])))
        a=np.array([[labels.index((i,r,t)) for t,u in vs] for r,s in vs])
        b=np.array([[labels.index((j,s,u)) for t,u in vs] for r,s in vs])
        C=G[a,b]
        w=np.array([int(high[i][x]@high[i][x])*int(high[j][v]@high[j][v]) for x,v in vs],object)
        assert np.array_equal((C*w)@C,C*d)
        for k,(x,v) in enumerate(vs):
            if scalar[i][x] or scalar[j][v]:assert not np.any(C[k])
        count+=int(np.sum(C.diagonal()*w))*(2*i+2)*(2*j+2)
    assert count==316*d
    print('PASS local projector rank',count//d)
    return G,d
def gram(G,d):
    T=np.array([E[0].ravel(),E[3].ravel(),(E[1]+E[2]).ravel()])
    # Triplet basis vectors are orthogonal with squared norms 1, 1, 2.
    weight=T@T.T
    assert np.array_equal(weight,np.diag([1,1,2]))
    a=np.kron(T,np.eye(8,dtype=int))
    B=a@rawB@a.T
    i,j=np.nonzero(G)
    H=np.zeros((24*24,24*24),np.int64)
    assert max(map(int,abs(G.ravel())))*int(max(abs(B.ravel())))**2*len(i)<2**62
    for r,s in zip(i,j):
        H+=int(G[r,s])*np.kron(B[r],B[s])
    assert np.array_equal(H,H.T)
    A=np.eye(9,dtype=int).reshape(9,3,3)
    M=np.eye(3,dtype=int)
    def cols(t):
        x=E[0]+t*E[3]
        Y=[E[1],E[2],E[3]-t*E[0]]
        def cc(s,y):return np.stack([kron(a,J@x@J.T,s,y).ravel() for a in A])
        V=cc(x,x)
        W=np.vstack([cc(y,x) for y in Y])
        P=np.diag([1,1,1+t*t])
        def val(A):
            i=np.flatnonzero(A.any(axis=0))
            C=A[:,i].astype(object)
            return C@H[np.ix_(i,i)].astype(object)@C.T
        # The projector terms already use the triplet embedding through B.
        # The norm needs its Gram factor on both sites as well.
        norm=(V@V.T).astype(object) @ np.kron(weight,weight)
        direct=np.stack([kron(e,J@x@J.T,x,x).ravel() for e in np.kron(T,T)])
        assert np.array_equal(norm,direct@direct.T)
        return np.kron(P,val(V))+(1+t*t)*val(W),np.kron(P,norm)*(3600*d)
    # Degree <= 8. Interpolation at nine distinct integers is exact.
    vals=[cols(t) for t in range(-4,5)]
    T=np.array([[F(math.comb(8,k)*t**k*(1-t)**(8-k)) for k in range(9)] for t in range(-4,5)],object)
    from flint import fmpz_mat
    Z=fmpz_mat([[int(z) for z in row] for row in T]).inv()
    Z=np.array([[F(int(z.numerator),int(z.denominator)) for z in row] for row in Z.tolist()],object)
    scale=math.lcm(*(z.denominator for z in Z.ravel()))
    Z*=scale
    assert np.array_equal(T@Z,scale*np.eye(9,dtype=int).astype(object))
    C=np.array([[int(v) for v in row] for row in Z],object)@np.array(vals,object).reshape(9,-1)
    for k,(m,n) in enumerate(C.reshape(9,2,27,27)):
        assert inertia(25*m-12*n)==27
    print("PASS 9 positive definite Bernstein matrices of order 27, factor 12/25")
def pairtest(h,G,d):
    # G tensored with the scalar projector on the other three W sites, summed over pairs.
    # rawB/60 for diagonal labels is norm(v)^2 times an orthogonal projector.
    p=[F(1,int(high[j][a]@high[j][a])) if scalar[j][a] and a==b else F(0) for j,a,b in labels]
    m=math.lcm(*(x.denominator for x in p))
    R=np.array([int(x*m) for x in p],object)[h]
    x=np.zeros(len(h),object)
    for i,j in it.combinations(range(5),2):
        x+=G[h[:,i],h[:,j]]*R[:,[t for t in range(5) if t!=i and t!=j]].prod(axis=1)
    return x,d*m**3
def residual(path,alpha):
    h,xs=inputs(path)
    assert alpha>0
    G,d=projector('pair.json')
    gram(G,d)
    u,k=pairtest(h,G,d)
    q,l=xs[2]
    A=alpha*k*q-l*u
    lookup={tuple(w):i for i,w in enumerate(h)}
    lookup.update({tuple(sorted(tr[w])):i for i,w in enumerate(h)})
    ranks=dim=0
    for js in it.combinations_with_replacement(range(3),5):
        vs,ids=indices(js,lookup)
        times=math.prod(2*j+2 for j in js)*120//math.prod(math.factorial(js.count(j)) for j in set(js))
        dim+=len(vs)*times
        if len(vs):ranks+=inertia(A[ids])*times
    assert dim==1774080 and ranks==856320
    print('PASS Qactive dominates pair projector sum, factor 1/',alpha,'rank',ranks)
if __name__=='__main__':residual('certificate.json.gz',int(sys.argv[1]) if len(sys.argv)>1 else 10000)
