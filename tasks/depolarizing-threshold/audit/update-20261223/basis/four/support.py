"""Structural test beyond the four-use endpoint.
Exact integer support of the two forced spaces used in the gap argument.
The bound for arbitrary inputs is proved in the accompanying note.
"""
from pathlib import Path
from fractions import Fraction as F
import sys
import itertools as it
import numpy as np
if not __debug__: raise RuntimeError('Assertions required')
sys.path.insert(0,str(Path(__file__).resolve().parent/'endpoint'))
import spans as s
from local import swap,S12,S23


def certificate():
    s.setup()
    # spin label 1, column 0 is W singlet and three symmetric inputs.
    only=[]
    for j,U in enumerate(s.spins):
        for i,col in enumerate(U):
            if (np.array_equal(col@swap(0,1),-col) and
                np.array_equal(col@S12,col) and np.array_equal(col@S23,col)):
                only.append((j,i))
    assert only==[(1,0)]
    print('Singlet with symmetric inputs',only)
    for k in (0,1,2,3):
        count=total=bad=0
        for js in it.combinations_with_replacement(range(3),4):
            rows=s.rows4(js)
            a=s.pencil(js,k,rows)
            mask=np.array([any((j,i)==(1,0) for j,i in zip(js,row,strict=True))
                           for row in rows])
            nonzero=(a!=0).any(axis=(0,2))
            bad+=int(np.sum(nonzero&~mask))
            total+=int(np.sum(nonzero))
            count+=1
        print(k,count,'spin types, nonzero rows',total,'outside support',bad)
        assert count==15 and total>0
        if k<2:assert bad==0
        else:assert bad>0  # partial transpositions do not obey this support test
    margin=F(2,10**6)/36-816*F(4,10**12)
    assert margin>F(52,10**9)
    assert 2*margin/8>F(13,10**9)
    print('PASS positive margin per unscaled term',float(margin))


def diagnostic():
    gen=np.random.default_rng(202612232)
    def prob(u,axes):
        # Apply three disjoint antisymmetrizations on three four-qubit copies.
        w=np.einsum('i,j,k->ijk',u,u,u).reshape((2,)*12)
        for i,j in zip(axes,[0,0,4],strict=True):
            w=(w-w.swapaxes(i+j,i+j+4))/2
        return np.vdot(w,w).real
    def audit(u):
        u=u/np.linalg.norm(u)
        def small(j):
            w=np.moveaxis(u.reshape((2,)*4),j,0).reshape(2,8)
            return max(0.,np.linalg.eigvalsh(w@w.conj().T)[0])
        p=[small(i) for i in range(4)]
        gaps=[]
        for i,j,k in it.permutations(range(4),3):
            bound=p[i]*p[j]*p[k]/8
            gaps.append(prob(u,[i,j,k])-bound)
        assert min(gaps)>-1e-14
        return min(gaps)
    for _ in range(40):
        assert audit(gen.normal(size=16)+1j*gen.normal(size=16))>0
    assert abs(audit(np.kron([1,0],gen.normal(size=8))))<1e-12
    ghz=np.eye(16)[0]+np.eye(16)[15]
    assert audit(ghz)>0
    print('PASS 42 sample states, all 24 projection orders')


if __name__=='__main__':
    certificate()
    diagnostic()
