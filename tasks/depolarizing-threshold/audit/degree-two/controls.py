"""Small exact regression tests for the sign, normalization and endpoint examples."""
import tempfile, json, gzip
from pathlib import Path
import numpy as np
import plain, psd, identity
from fractions import Fraction as Q
from itertools import product
from contextlib import redirect_stdout
from io import StringIO

def check_schmidt():
    # Coordinates of the four unscaled operators in the real Pauli basis.
    I=np.eye(2,dtype=int)
    L=np.array([[0,0],[1,0]])
    Z=np.diag([1,-1])
    pauli=[I,L+L.T,L.T-L,Z]
    strings=list(product(range(4),repeat=2))[1:]
    P=np.stack([np.kron(pauli[i],pauli[j]) for i,j in strings])
    B=np.stack([np.kron(L,I),np.kron(I,L.T),np.kron(L,Z),np.kron(Z,L.T)])
    C=P.reshape(15,16)@B.reshape(4,16).T
    assert np.array_equal(C.T@P.reshape(15,16),4*B.reshape(4,16))
    def coefficient(a,b):
        comm=sum(i!=j and i*j!=0 for i,j in zip(a,b))%2==0
        w=sum(i!=0 for i in a+b)
        deg=sum(i!=j for i,j in zip(a,b))
        # Account for the sqrt(2) on every one-site term.
        def power(k):
            assert k%2==0
            return Q(2)**(k//2)
        return 2*((power(4-w-deg) if comm else 0)-power(4-2*w))
    K=np.array([[coefficient(a,b) for b in strings] for a in strings],object)
    # Entries have degree at most two and the kernel check degree at most five.
    for z in range(6):
        X=P@np.array([1,0,0,z])
        A=C.T@(K*(X@X.T))@C
        H=np.array([[4*z*z,0,-2*z*z,2*z],[0,4,-2*z,2],
                    [-2*z*z,-2*z,1+2*z*z,-z],[2*z,2,-z,2+z*z]])
        assert np.array_equal(A,8*H)
        w=np.array([1+z*z,z*(1+z*z),2*z*z,-2*z])
        assert not np.any(H@w)
    print("PASS Schmidt kernel polynomial, degree <= 5, six exact evaluations")

def negative():
    for check in [psd.test,plain.inertia]:
        assert check(np.array([[1,1],[1,1]],object))==1
        with redirect_stdout(StringIO()):
            try: check(np.array([[1,2],[2,1]],object))
            except (AssertionError,np.linalg.LinAlgError): pass
            else: raise AssertionError('Indefinite matrix accepted')
    with gzip.open('certificate.json.gz','rt') as f: data=json.load(f)
    data[0][1][0]+=1
    with tempfile.TemporaryDirectory() as work:
        path=Path(work)/'mutated.gz'
        with gzip.open(path,'wt') as f: json.dump(data,f)
        log=StringIO()
        with redirect_stdout(log):
            try: identity.check(path)
            except AssertionError:
                assert 'residual ' in log.getvalue() and 'residual 0 ' not in log.getvalue()
            else: raise AssertionError('Perturbed numerator accepted')
    print("PASS both sign tests reject an indefinite matrix, identity rejects a one-unit edit")
if __name__=='__main__':
    check_schmidt()
    negative()
