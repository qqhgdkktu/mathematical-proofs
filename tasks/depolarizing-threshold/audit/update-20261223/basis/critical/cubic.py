"""Two-copy bound for the third order term at a padded critical triple."""
from multi import *
from verify import kron


def certify():
    n=N.ncols()
    from verify import h
    K0=T(N)*K*N
    J=(kron(K0,eye(n))+kron(eye(n),K0))/2
    assert pd(K0)
    def image(x,y):
        Y=phi(x*T(y))
        return flat(Y*L+L*Y-2*phi((F*x)*T(y)))
    Y=cat([image(x,y) for x in full for y in full])
    # For B_ij=image(i,j), the realigned entry at (i,l),(j,k)
    # is the HS inner product <B_ij,B_kl>.
    A=arr(T(Y)*Y).reshape(n,n,n,n)
    M=mat(A.transpose(0,3,1,2).reshape(n*n,n*n))
    M=(M+T(M))/2
    t=1-2*h
    w=((1+t*t)/2)**2
    assert 0<t<1 and abs((1-3*t*t)/2)<(1+t*t)/2
    for sign in (-1,1):
        assert pd(R('.324')*J+sign*w*M)
    print("PASS two-copy bound. Matrix order",n*n,"pair factor",w.str(12))
    return M,J


def test(M,J):
    # Compare against a direct application of the full five-use map.
    from state import root
    h=float(root()[0])*2/3
    def conv(v):return np.array(v.tolist(),float)
    def apply(Y):
        for k in (1,2,4,8,16):
            p=np.arange(32)^k
            mask=((p[:,None]^p[None,:])&k)==0
            Y=(1-2*h)*Y+(Y+Y[np.ix_(p,p)])*mask*h
        return Y
    swap=np.eye(4).reshape(2,2,2,2).transpose(0,1,3,2).reshape(4,4)
    t=1-2*h
    u=t*t*swap+(1-t*t)*np.eye(4)/2
    S=np.kron(u,u).reshape([2]*8).transpose(0,2,1,3,4,6,5,7).reshape(16,16)
    W=np.kron(conv(L),np.eye(4))
    rng=np.random.default_rng(202612233)
    errors=[]
    for j in range(12):
        c=rng.normal(size=(7,4))+1j*rng.normal(size=(7,4))
        if j==0:
            c*=0
            c[2,0]=1
        c/=np.linalg.norm(c)
        Z=np.kron(c,c)
        x=(conv(N)@c).ravel()
        R0=np.outer(x,x.conj())
        V=apply(R0)
        B=V@W+W@V-2*apply(apply(W)@R0)
        cost=np.vdot(B,B).real
        expect=np.vdot(Z,conv(M)@Z@S).real
        ref=np.trace(V@(W.T@W+W@W.T)).real
        errors.append(abs(cost-expect))
        assert abs(np.vdot(Z,conv(J)@Z).real-ref)<1e-12
        assert cost<.324*ref
        if not j:
            assert .3228<cost/ref<.3229
            print("boundary ratio",cost/ref)
    assert max(errors)<1e-12
    print("PASS 12 direct tests. Maximum swap error", max(errors))


if __name__=='__main__':
    test(*certify())
