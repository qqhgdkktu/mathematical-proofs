"""Certificate for the five-site exclusion and the three-copy obstruction.
Run with ordinary CPython, without -O. No sampling enters these checks.
"""
from fractions import Fraction as F
import itertools as it
import sys
from pathlib import Path
if not __debug__: raise SystemExit('Run with assertions enabled')
Z0=F(9639629766787,10**14)
R0=(1-Z0**2)/(3+Z0**2)
TAU=F(1,5200000)
DELTA=F(1,2250)
Z1=F('.0963962976678705626686338320620868707045807649312116521')
ETA=F(1,10**48)

def constants():
    sys.path.insert(0,str(Path(__file__).resolve().parent/'local5'))
    from state import root, orbits
    from flint import arb
    q,z,*w=root()
    assert abs(sum(int(v[7,0])*a for a,v in zip(w,orbits))) > arb('.13')
    p=(DELTA/(1-DELTA**2/2))**2
    rx=(F('.00055')-F('3.01')*F('.902')*(1+1/F('.00177')+1/F('.00219'))*p)/(F('3.01')*(1+p))
    assert rx>F('5.25e-7')
    print('local coefficient',float(rx),'full support PASS')
    assert abs(z-arb(Z1.numerator)/Z1.denominator)<arb('1e-52')
    assert abs(z-arb(Z0.numerator)/Z0.denominator)<arb('1e-14')
    assert abs((1-z*z)/(3+z*z)-arb(1)/3)>arb('.004')
    assert F('.329')<R0<F('.33')
    assert Z0**2/(3+Z0**2)>F('.00308')
    # There is no need to divide by marginal Bloch lengths outside this branch.
    assert TAU*5/3<F('.00057')**2
    assert 1-F('.00057')>F('.9996')**2
    assert R0/(1+F('.9996'))<F('.166')
    assert 1/(2*F('.9996')**3)<F('.502')
    assert 1/(2*(1-2*TAU))<F('.502')
    assert F('.083')*F('.00057')+F('1.004')*TAU<F('.00005')
    assert 4*(F('.00308')-F('.00005'))>=F('.01212')
    assert F('1.01')*F('.083')**2/F('.01212')<F('.575')
    assert 101*F('1.004')*TAU/F('.01212')<F('.002')
    assert F('1.002')*F('1.004')<F('1.007')
    assert F('.575')<F('1.007')*F('.6')
    assert F('1.007')*TAU<(DELTA-F(1,10**12))**2
    # In fact an entire smaller tube passes the polynomial test.
    eta=F(1,10**5)
    assert 2*eta/R0 < F('.000061')
    assert (2+F('.000061'))*F('.000061')<F('.000123')
    # Rotating three marginal axes, including the state perturbation.
    assert 1+6/R0<20
    # Upper bound on the scalar AM–GM remainder by the tangent to the product
    # at (1,1,1) and the elementary inequality sqrt(1+s) >= 1+s/2-s^2.
    e=F('.000123')
    assert (1-e/2-e*e)>0
    assert (F(1,2)+e)**2<1
    assert (3*e**2+3*(e/2+e*e)**2+(e/2+e*e)**3+e**2/2)<5*e**2
    assert eta**2+F('.6')*3*e**2+(5*e**2+2*(1+e)**3*400*eta**2)/2 < TAU
    # Tangent estimate on a trial frame a with 1-F(a) <= .007^2.
    s=F('.008')
    assert F('.329')<(1-Z1**2)/(3+Z1**2)
    assert (1-F('.0071')**2/2)**2<1-F('.007')**2
    assert F('.0071')+DELTA+ETA<s
    b=F('3.04')
    assert b*F('.329')>1 and 1-b*b*s*s>F('.999')**2
    assert 1/(1+F('.999'))<F('.501')
    assert 3*(1+F('.501'))*b*b<42
    assert 1+42*s<F('1.34')
    assert Z1**2/(3+Z1**2)>F('.055')**2
    assert F('1.34')*s/F('.055')<F('.2')
    assert (1-F('.1')**2)*F('1.006')**2>1
    assert F('1.006')*F('1.34')/F('.055')<25
    assert F('1.006')*3*b<F('9.2')
    assert F('2.34')+F('9.2')**2*s/2<F('2.68')
    assert F('9.2')*F('2.68')/2+F('9.2')*F('1.34')+25*F('1.006')*F('1.34')/2 <42
    assert (1-2*F('.007')**2)*(1-s*s/4)-84*F('.007')>F('.25')
    print('LOCAL CUT AND TANGENT CONSTANTS PASS')

def count(pi,words):
    # Independent permutation of the three copies on each of three sites.
    ans=[0]*7
    for v in it.product(words,repeat=3):
        w=tuple(sum(v[pi[j][k]]&(1<<j) for j in range(3)) for k in range(3))
        if all(y in words for y in w):
            ans[v.count(7)+w.count(7)]+=1
    return ans

def cubic():
    perm=list(it.permutations(range(3)))
    for i,pi in enumerate(it.product(perm,repeat=3),1):
        p=count(pi,(1,2,4,7))
        w=sum(count(pi,(1,2,4)))
        g=sum(count(pi,(0,7)))
        # D^3 times weights of the normalized product, W and GHZ are
        # z^2(1-z^2)^2, 27(1-z^2)^2, 16 z^2(5-z^2).
        assert p==[w,0,1-2*w+10*g,0,-2+w-2*g,0,1],(pi,p,w,g)
    assert i==216
    # Permutations span the single-site commutant. Check dimension 5 directly
    # by exact rank of commutation with collective X and Z on three copies.
    import numpy as np
    from flint import fmpz_mat
    I=np.eye(8,dtype=int)
    swapm=np.stack([I.reshape(2,2,2,8).transpose(*p,3).reshape(8,8) for p in perm])
    X=sum(I[np.arange(8)^(1<<j)] for j in range(3))
    Z=np.diag([3-2*i.bit_count() for i in range(8)])
    eq=[]
    for A in [X,Z]:
        assert np.array_equal(A@swapm,swapm@A)
        eq.extend((np.kron(I,A)-np.kron(A,I)).tolist())
    assert fmpz_mat(eq).rank()==59
    assert fmpz_mat(swapm.reshape(6,-1).tolist()).rank()==5
    print('CUBIC MOMENT OBSTRUCTION PASS 216')
if __name__=='__main__':
    constants()
    cubic()
