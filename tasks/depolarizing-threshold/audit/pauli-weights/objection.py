"""Small exact falsifier for an order-two sufficient condition proposed as universal."""
from fractions import Fraction as F
import itertools as it
import numpy as np
if not __debug__:raise RuntimeError('Assertions required')
q=F('0.2213922215771')
assert 0<F('0.22139222157712458061741315580171')-q<F('2.5e-14')
assert F('0.22139222157712458061741315580172')-q<F('2.5e-14')
P=[np.eye(2,dtype=int),np.array([[0,1],[1,0]]),np.array([[0,1],[-1,0]]),np.diag([1,-1])]
# iY and Y act by the same conjugation.
w=[1-q,q/3,q/3,q/3]
u=np.array([0,10,10,0,10,0,0,1],int)
W=np.array([[0,-1,-1,0,-1,0,0,0],[2,0,0,0,0,0,0,0],[2,0,0,0,0,0,0,0],
 [0,10,10,0,-1,0,0,1],[2,0,0,0,0,0,0,0],[0,10,-1,0,10,0,0,1],
 [0,-1,10,0,10,0,0,1],[-1,0,0,10,0,10,10,0]],int)
def orbit(A):
    for i,j,k in it.product(range(4),repeat=3):
        V=np.kron(P[i],np.kron(P[j],P[k]))
        yield (i,j,k),w[i]*w[j]*w[k],(V@A@V.T@u).astype(object)
def conditional(B):
    rows={}
    for i,p,x in orbit(W):
        key=tuple(i[k] for k in B)
        t,a=rows.get(key,(0,0))
        rows[key]=(t+p,a+p*x)
    return sum(a@a/t for t,a in rows.values())
def run():
    den=int((u@u)*np.sum(W**2))
    E=[F(0)]*4;values={}
    for j in range(4):
        for B in it.combinations(range(3),j):
            values[B]=conditional(B)-sum(x for k,x in values.items() if set(k)<=set(B))
            E[j]+=values[B]/den
    norm=lambda M:sum(p*int(a@a) for i,p,a in orbit(M))/den
    N=(norm(W)-norm(W.T))/2
    assert sum(E)==norm(W) and all(t>=0 for t in values.values())
    truncated=sum(E[1:3])-N
    actual=truncated+E[3]
    assert truncated < -F('0.0005386') and actual > F('0.0005471')
    # Embedding u with two spectators and W with I_4 divides normalized numbers by four.
    assert -truncated/4>F('0.0001346') and actual/4>F('0.0001367')
    assert (10+20*(5*2+10*4))*F('2.5e-14')<F('3e-11')
    print('normalized three-site E',list(map(float,E)),'N',float(N))
    print('five-site truncated',float(truncated/4),'full f/2',float(actual/4))
    print('PASS strict opposite signs after transfer to q3')
if __name__=='__main__':run()
