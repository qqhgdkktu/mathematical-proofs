"""Matrix-free quadratic pencil witness by a scalar inverse series."""
from pencil import coeffs,channel,vect,mat,form,Mat,Poly,np,sys,sha256,time
from functools import lru_cache
def setup(n,p,t):
    # A at the product input. The output is diagonal and the channel preserves
    # row XOR column. Remove the last diagonal matrix unit throughout.
    I=np.eye(n,dtype=np.int64)
    u=I[0];j=np.arange(n)
    rho=channel(np.outer(u,u),p,t)
    C=channel(I[:,:,None]*u[None,None,:],p,t)
    assert np.array_equal(rho,np.diag(np.diag(rho)))
    D=rho.diagonal()[:,None]+rho.diagonal()[None,:]
    V=np.zeros((n,n,n),np.int64)
    J=j[:,None]^j
    assert np.all((C==0)|(j[:,None,None]==J))
    for k in range(n):
        S=j[:-1] if not k else j
        z=C[k,S^k,S]
        A=(np.diag(D[S^k,S])-2*np.outer(z,z))%p
        if not mat(A,p).det():raise ValueError(('singular base',k))
        inv=np.array(mat(A,p).inv().tolist(),np.int64)
        assert np.array_equal((A@inv)%p,np.eye(len(S),dtype=np.int64))
        V[k,:len(S),:len(S)]=inv
    def solve(R):return ((V@R[J,j][:,:,None])[:,:,0]%p)[J,j]
    return solve
def reconstruct(seq,p,N):
    assert len(seq)==2*N
    F=Poly(seq,p)
    x=Poly([0,1],p)
    U=x**len(seq)
    a,b=U,F
    h,g=Poly([],p),x**0
    while b.degree()>=N:
        q,r=divmod(a,b)
        a,b=b,r
        h,g=g,h-q*g
    print('degrees',b.degree(),g.degree(),'gcd',g.gcd(b).degree(),g.gcd(g.derivative()).degree(),flush=True)
    assert g.degree()==N and b.degree()<=N-2
    assert (F*g-b)%U==0 and g.gcd(b).degree()==g.gcd(g.derivative()).degree()==0 and g[0]!=0
    return g*pow(int(g[0]),-1,p)
def run(bits=6,p=1009,t=467,seed=13):
    start=time.monotonic()
    coeffs(p,t)
    n=2**bits;d=n*n-1
    assert bits in range(2,7) and 2<=p<2**16 and 0<t<p
    # Before each modular reduction use int64. Largest possible bound on
    # unsigned absolute intermediate values here is <= 16*n*n*p**3.
    assert 16*n*n*p**3<2**63
    solve=setup(n,p,t)
    u=np.eye(n,dtype=np.int64)[0];v=vect(n,p,seed)
    print('v',v,flush=True)
    K=np.stack([np.outer(u,v)+np.outer(v,u),np.outer(v,v)])%p
    rho=channel(K,p,t)
    def step(states):
        s=(rho@states+states@rho).sum(axis=0)%p
        w=(channel(states,p,t)@K).sum(axis=0)%p
        return solve((2*channel(w,p,t)-s)%p)
    rhs=np.diag(np.array([1 if (i&1)==0 else p-1 for i in range(n)],dtype=np.int64))
    rhs[-1,-1]=0
    y=np.stack([solve(rhs),np.zeros_like(rhs)])
    data=[]
    for i in range(4*d):
        data.append(int((rhs.ravel()@y[0].ravel())%p))
        z=step(y)
        y[1]=y[0]
        y[0]=z
        if i%4096==0:print('step',i,round(time.monotonic()-start,3),flush=True)
    g=reconstruct(data,p,2*d)
    print('digest',sha256(','.join(str(int(v)) for v in g.coeffs()).encode()).hexdigest())
    if bits<=5:
        c=form(u,p,t).det()
        for x in (0,1,7,23):
            assert form(u+x*v,p,t).det()==c*g(x)
    print('PASS',bits,round(time.monotonic()-start,3),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
