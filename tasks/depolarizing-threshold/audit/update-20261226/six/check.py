"""Numerical controls, exact purity and frame bounds. No replacement for interval replay."""
from walk import (np,here,base,new,channel,product,delta,loss,objective,
                  phi,unit,exact,ent,T,Q)
from centers import digest,key,max_purity
from marginal import cases,u,A,deficit,F,lo
from itertools import product as words
if not __debug__: raise RuntimeError('Assertions required')
def frame():
    # Rows are <Ra| restricted to the four even words, ordered by bit reversal
    # (bitwise complement of 001, 010, 100, 111), after factoring amplitudes.
    H=[]
    for mask in (0,3,5,6):
        H.append([(-1)**(mask.bit_count()//2+(mask&j).bit_count()) for j in (1,2,4,7)])
    H=np.array(H)
    assert np.array_equal(H.T@H,4*np.eye(4,dtype=int))
    z=F('.09639629766787')-F('2e-12')
    assert z>0 and z*z/(3+z*z)>F(1,18**2)
    print('PASS 4 Pauli signs and rational 1/18 bound')
def direct():
    # Full matrix calculation, independent of the three-site reduction.
    X=np.array([[0,1],[1,0]])
    Z=np.diag([1,-1])
    for n,hi,eps,c in cases:
        hi,eps,c=map(F,[hi,eps,c])
        d=2**n
        labels=[1]*3+[3]*(n-3) # indexed I,X,Y,Z
        P=np.eye(1)
        for label in labels:P=np.kron(P,X if label==1 else Z)
        x=unit(np.kron(np.asarray(u,float),np.eye(d//8)[0]))
        W=np.kron(np.asarray(A,float),np.eye(d//8))+float(c)*P
        for q in (lo,hi):
            t=1-4*float(q)/3
            for e in (F(0),eps):
                D=lambda M:phi(M,t)+float(e)*P*np.vdot(P,M)/d
                rho=D(np.outer(x,x))
                y=D(W)@x
                f=np.trace(rho@(W.T@W+W@W.T))-2*y@y
                assert abs(float(deficit(n,q,e,c))-f)<8.e-15
        # Exact proper marginal condition by cancellation on each site.
        for label in labels:
            assert sum(1 if g in (0,label) else -1 for g in range(4))==0
    print('PASS 12 full matrix controls on rational witness formulas and marginal signs')
def walk():
    data=np.load(here/'walk.npz',allow_pickle=False)
    r,pairs=data['rows'],data['U']
    assert r.shape==(64,20) and pairs.shape==(64,4,2,64)
    assert r[:,-1].max()<3.49e-9
    old=set((base/'prior-sha256.txt').read_text().splitlines())
    for name in (base/'barrier.npz',new/'subspaces.npz'):
        old.update(digest(key(x)) for x in np.load(name)['U'].reshape(-1,64))
    assert len(old)==916
    seen=set()
    assert np.max(abs(np.linalg.norm(pairs,axis=-1)-1))<2.e-15
    rng=np.random.default_rng(128812)
    M=rng.normal(size=(64,64))+1j*rng.normal(size=(64,64))
    assert np.max(abs(channel(M,product)-phi(M)))<1.e-14
    for i in range(64):
        assert r[i,0]==i%4 and r[i,1]==(i//4)%4
        for j,c in enumerate((.994,.67,.23,0)):
            p=pairs[i,j]
            gap,_,e=exact(p[0])
            f=loss(p.ravel().view(float),product+c*delta[i%4])[0]
            vals=[f,gap,.5-e[-2],min(ent(p[0])[0])]
            assert np.max(abs(r[i,3+4*j:7+4*j]-vals))<2.e-12
        z=pairs[i,3,0]
        s=digest(key(z))
        assert s not in old and s not in seen
        seen.add(s)
        if r[i,16]<2.e-14: assert 1-max_purity(z)<F('7.2e-13')
    assert np.count_nonzero(r[:,16]<2.e-14)==16
    assert np.argmin(r[:,16])==28
    assert np.count_nonzero(r[:,11]<0)==42
    print('PASS all 256 stage scores and modes, 64 final signatures distinct vs 916, 16 near products')
    logs=(here/'certify_walk.log').read_text().splitlines()
    assert len(logs)==69 and logs[-1]=='PASS 64 final and 4 intermediate all-W interval tests'
    expected={(i,3) for i in range(64)}|{(k+4*int(np.argmin(r[k::4,12])),2) for k in range(4)}
    for line in logs[:-1]:
        i,j,b,msg=line.split(maxsplit=3)
        i,j=int(i),int(j)
        expected.remove((i,j))
        assert msg.startswith(('two lowest modes','strict diagonal dominance'))
        assert F(b)==F(500000000-max(0,int(1.e9*r[i,4+4*j])-1),10**9)<=F(1,2)
    assert not expected
    print('PASS 68 log records; replay certify_walk.py for proof')
if __name__=='__main__':
    frame();direct();walk()
