"""Deflate one output mode, enclose the entire operator pencil on a closed ball."""
from quotient import np,here,sys,time
from pair import phi
from certify import mat,adj,arb,acb_mat,q,adj_phi_stack,d
from fractions import Fraction as F
if not __debug__:raise RuntimeError('Assertions required')
# index, lower rho, sqrt(2*m) lower, sqrt(b) upper, lower D_X, radius
balls=[
 (59,'.00360','.08485','.6900','.00400','.000580'),
 (3,'.000344','.0262','.6991','.00143','.000090'),
 (16,'.000344','.0262','.7001','.00144','.000083'),
 (47,'.000151','.0173','.6977','.00193','.000073'),
 (49,'.000151','.0173','.6983','.00197','.000072')]
def check_constants(row):
    i,m,s,j,delta,r=row
    m,s,j,delta,r=map(F,[m,s,j,delta,r])
    assert 0<s and s*s<=2*m and 0<2*j*j<1 and r>0 and delta>0
    h=F('0.22139222157712458061741315580171')*2/3
    a=F('1.415')*F('.853')**3
    c=((1+F('.705')**2)/2)**3
    assert 1-h<F('.853') and 1-2*h<F('.705') and F('1.415')**2>2
    A,C=a/s,c/s
    L,K=a*F('3.5'),c*F('3.5')
    N=(1-r*A)**2-2*(j+r*C)**2
    M=F('1.e-8')/s+r*(L+F('.71')*A+2*K*j+C)+r*r*(L*A+2*K*C)
    assert 1-r*A>0 and N>0 and delta*N>M*M,(i,float(N),float(delta*N-M*M))
    return float(N),float(M),float(delta*N-M*M)
def positive(H):
    n=H.nrows()
    M=np.array(H.tolist(),complex)
    L=np.linalg.cholesky((M+M.T.conj())/2)
    B=mat(np.linalg.inv(L))
    G=B*H*adj(B)
    margin=min(G[i,i].real-sum(abs(G[i,j]) for j in range(n) if i!=j) for i in range(n))
    assert margin>0
def channel(M):
    h=2*q/3;k=1-h;t=1-2*h
    R=acb_mat(d,d,M.entries())
    for bit in (1,2,4,8,16,32):
        for i in range(64):
            if i&bit:continue
            for j in range(64):
                if j&bit:continue
                a,b=R[i,j],R[i+bit,j+bit]
                R[i,j],R[i+bit,j+bit]=k*a+h*b,h*a+k*b
                R[i+bit,j]*=t;R[i,j+bit]*=t
    return R
def hs2(M):
    return sum(abs(z)**2 for z in M.entries())
def verify(row,pair):
    i,m,s,j,delta,r=row
    a,v=pair
    I=mat(np.eye(d))
    u=mat(a[:,None]);u=u/((adj(u)*u)[0,0].real.sqrt())
    C=adj_phi_stack(u)
    rho=acb_mat(d,d,(C*u).entries())
    positive(rho-I*arb(m))
    l,P=np.linalg.eigh(phi(np.outer(a,a.conj())))
    T=P.conj().T
    S=phi(np.outer(v,a.conj()))
    X=mat(P@((T@S@P)/(l[:,None]+l[None,:]))@T)
    B=channel(X)
    Q=channel(adj(X)*X+X*adj(X))
    w=B*u
    wn=(adj(w)*w)[0,0].real
    assert wn>abs((adj(u)*w)[0,0])**2 and wn<arb('.25')
    assert hs2(X)<arb('3.5')**2 and (adj(u)*Q*u)[0,0].real<arb('.71')**2
    positive(Q-2*adj(B)*B-I*arb(delta))
    E=rho*X+X*rho-channel(w*adj(u))/wn.sqrt()
    assert hs2(E)<arb('1.e-16')
    # As in sixbase/certify.py, with a different target b I + w w*.
    M=phi(np.einsum('ki,j->kij',np.eye(d),a.conj()),1-4*float(q)/3)
    W=P@((T@M@P)/(l[:,None]+l[None,:]))@T
    trial=[mat(R) for R in W]
    Y=acb_mat(d,d*d,[z for m0 in trial for z in m0.entries()]).transpose()
    E=C-acb_mat(d,d*d,[z for m0 in trial for z in (rho*m0+m0*rho).entries()]).transpose()
    U=adj(C)*Y+adj(Y)*E-u*adj(u)/2+adj(E)*E/(2*arb(m))
    positive(I*arb(j)**2+w*adj(w)-U)
if __name__=='__main__':
    data=np.load(here/'quotient.npz',allow_pickle=False)
    t=time.monotonic()
    for row in balls:
        constants=check_constants(row)
        verify(row,data['U'][row[0],2])
        print(*row,*constants,round(time.monotonic()-t,3),flush=True)
    print('PASS five closed balls')
