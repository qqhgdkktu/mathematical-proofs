"""Numerical cross-check of the weighted proof, not used as a certificate.
Use complex, unnormalized test operators and an independent 3-point phase average.
"""
from cross import H,phi,T,draw,split,cost
import numpy as np
if not __debug__:raise SystemExit('Assertions required')
def unit(x):return x/np.linalg.norm(x)
a=unit(np.array([0,1,1,0,1,0,0,.09639629766787],complex))
def main():
    err=0.; count=0; ratio=0.
    for k,m,alpha,y,V in [(1,4,.1475,9.4e-6,.793),(2,3,.0016,1.02e-5,.917)]:
        D,d=2**k,2**m
        for i in range(32):
            if k==1:b=draw(2)
            else:b=unit(np.array([1.,0.,0.,i/31])) if i%2==0 else draw(4)
            c=draw(d) if i%3 else (a if m==3 else np.kron(a,draw(2)))
            v=np.kron(b,c)
            z=(np.eye(D)-np.outer(b,b.conj()))@draw(D,d)@(np.eye(d)-np.outer(c.conj(),c))
            z=unit(z.ravel())
            U,s,R=np.linalg.svd(z.reshape(D,d),full_matrices=False)
            # Omit the null singular vector.
            assert s[-1]<1e-14
            N=draw(D*d,D*d)
            Y=N-np.kron(np.eye(D),split(N,b,c))
            L=draw(d,d)
            X=np.kron(np.eye(D),L)
            F=cost(c,L); G=cost(v,Y)
            blocks=Y.reshape(D,d,D,d).transpose(0,2,1,3)
            total=sum(cost(c,B) for row in blocks for B in row)
            assert G>=alpha*total and G>=y*np.linalg.norm(Y)**2 and F<=V
            actual=np.vdot(Y,H(z,v,X)+H(v,z,X))
            sum1=sum2=0.
            rec=0j
            for j in range(D-1):
                r=R[j]
                P=phi(np.outer(U[:,j],b.conj()))
                for A,rev in ((P,False),(P.conj().T,True)):
                    B=np.einsum('ij,ijab->ab',A.conj(),blocks)
                    sum1+=cost(c,B);sum2+=np.linalg.norm(B)**2
                    left,right=(c,r) if rev else (r,c)
                    cross=np.vdot(B,H(left,right,L))
                    rec+=s[j]*cross
                    # Fourier coefficient of <B,H(c+e^it r)L>
                    ph=1j*np.exp(2j*np.pi*np.arange(3)/3)
                    val=sum((e if rev else e.conjugate())*np.vdot(B,H(c+e*r,c+e*r,L)) for e in ph)/3
                    err=max(err,abs(cross-val))
                    assert abs(cross)<=np.sqrt(cost(c,B)*cost(r,L))+np.sqrt(cost(r,B)*F)+1e-14
                    count+=1
            err=max(err,abs(actual-rec))
            assert sum1<=T*T*total+1e-14 and sum2<=T*T*np.linalg.norm(Y)**2+1e-14
            bound=T*np.sqrt(2*V*G)*(np.linalg.norm(L)/np.sqrt(alpha)+np.sqrt(F/y))
            ratio=max(ratio,abs(actual)/bound)
            assert abs(actual)<=bound
    assert err<1e-12 and count==256
    print('PASS 64 weighted product tests, 256 Fourier coefficients, max reconstruction discrepancy',err)
    print('Sample maximum ratio to the coarse upper bound',ratio)
if __name__=='__main__':main()
