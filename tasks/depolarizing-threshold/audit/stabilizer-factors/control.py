"""Direct tensor check without graph weights. Floating point regression tests only."""
import numpy as np
from itertools import product
from math import sqrt
q=3*(1-1/sqrt(2))/4
def unit(u):return u/np.linalg.norm(u)
def effects(u,q):
    N=len(u)
    def noise(X):
        ar=np.arange(N)
        for k in range(N.bit_length()-1):
            b=1<<k
            X=(1-4*q/3)*X+(2*q/3)*(((ar[:,None]^ar)&b)==0)*(X+X[ar^b][:,ar^b])
        return X
    p,V=np.linalg.eigh(noise(np.outer(u,u.conj())))
    C=np.stack([V.conj().T@noise(np.outer(z,u.conj()))@V for z in np.eye(N)],axis=-1)
    def R(x):
        return np.einsum('ijk,ijl,ij->kl',C.conj(),C,x/((1-x)*p[:,None]+x*p))
    return R
def top(M):return np.linalg.eigvalsh(M)[-1]
a=unit(np.array([1.,0,0,1.]))
b=unit(np.array([1.,2j,1-2j,-3.]))
for x in [a,b,np.kron(a,b)]:
    F=effects(x,q)(.5)
    assert np.linalg.norm(F@x-x/2)<1e-12
    assert top(F)<.5+1e-12
assert top(effects(a,q-.001)(.5))>.5
# A single scalar slope chosen at the origin of the centered variable
# works for the one-site distinguished transition.
t=1/sqrt(2)
s=1-t*t*(t+t*t)/((1+t)/2)
for x in np.linspace(0,1,51):
    v=effects(np.array([1.,0]),q)(x)[1,1]
    assert abs(v-x*t*t/((1-t)/2+x*t))<1e-13
    assert v<=.5+(x-.5)*s+1e-13
print('Tensor and endpoint controls PASS')
