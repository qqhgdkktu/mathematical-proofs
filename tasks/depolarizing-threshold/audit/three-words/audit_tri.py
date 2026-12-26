"""Numerical audit of three-word sectors. Run with the path to tri.py.
Default: t=542/769 via audit_sectors. Add 12/17 as the second argument
to compare gram() at t=12/17 when n>=4 (n=3 keeps t=542/769).
Add --polarize to cover all six independent quadratic coefficients.
No assertions about determinant interpolation or its exact sign.
"""
from collections import defaultdict, Counter
from itertools import chain
from fractions import Fraction
from pathlib import Path
import sys
import numpy as np
from scipy import sparse
from scipy.linalg import solve,eigh

if not __debug__:raise RuntimeError('Assertions required')
T=542/769
rng=np.random.default_rng(726123)
errors=defaultdict(float)

def close(x,y,key,eps=3.e-10):
    x,y=np.asarray(x),np.asarray(y)
    assert x.shape==y.shape,(key,x.shape,y.shape)
    err=float(np.max(np.abs(x-y),initial=0))
    scale=max(1.,np.max(np.abs(x),initial=0),np.max(np.abs(y),initial=0))
    assert err<=eps*scale,(key,err,scale)
    errors[key]=max(errors[key],float(err/scale))

def channel(X):
    """Apply t X+(1-t) I/2 tensor partial trace at each site."""
    d=X.shape[-1]
    result=X.copy()
    for b in range(d.bit_length()-1):
        m=1<<b
        A=result.reshape(-1,d//(2*m),2,m,d//(2*m),2,m)
        tr=A[:,:,0,:,:,0,:]+A[:,:,1,:,:,1,:]
        A*=T
        for bit in (0,1):A[:,:,bit,:,:,bit,:]+=((1-T)/2)*tr
    return result

def classes(sizes):
    n=sum(sizes)
    d=2**n
    groups=[tuple(range(sum(sizes[:i]),sum(sizes[:i+1]))) for i in range(3)]
    A,B,C=[sum(1<<j for j in g) for g in groups]
    bits=[tuple((v>>i)&1 for i in range(n)) for v in range(d)]
    def key(i,j):
        # The annihilator of span(B-A,C-A) has all within-group differences.
        # If A is nonempty, it has also the sum over three group anchors.
        delta=[x-y for x,y in zip(bits[i],bits[j])]
        internal=tuple(delta[l]-delta[g[0]] for g in groups for l in g[1:])
        if sizes[0]:return internal+(sum(delta[g[0]] for g in groups),)
        return internal
    words=defaultdict(list)
    units=defaultdict(list)
    for i in range(d):
        words[key(i,A)].append(i)
        for j in range(d):units[key(i,j)].append((i,j))
    assert sum(map(len,units.values()))==d*d and set(words)<=set(units)
    def signature(vs):
        return tuple(sorted(tuple((v&g).bit_count() for g in (A,B,C)) for v in vs))
    sectors={}
    active=set()
    for charge,vs in words.items():
        cells=defaultdict(list)
        for i,g in enumerate(groups):
            for l in g:cells[i,tuple(bits[v][l] for v in vs)].append(l)
        orb=defaultdict(list)
        for i,j in units[charge]:
            sig=tuple(tuple(sorted(2*bits[i][l]+bits[j][l] for l in group)) for group in cells.values())
            orb[sig].append(i*d+j)
            active.add(i*d+j)
        orbits=[tuple(orbit) for orbit in orb.values()]
        ids=list(chain.from_iterable(orbits))
        E=sparse.csr_matrix((np.ones(len(ids)),(np.repeat(np.arange(len(orbits)),list(map(len,orbits))),ids)),
                            shape=(len(orbits),d*d))
        sectors[tuple(vs)]=(signature(vs),orbits,E)
    return (A,B,C),sectors,sorted(set(range(d*d))-active)

def audit(sizes,amps,support,sectors,silent,api):
    d=1<<sum(sizes)
    u=np.zeros(d)
    u[list(support)]=amps
    # Compute full Schur operator using all d^2 matrix entries, without symmetry.
    rho=channel(np.outer(u,u))
    lam,V=eigh(rho)
    assert lam[0]>0
    C=channel(np.eye(d)[:,:,None]*u[None,None,:])
    Y=V@((V.T@C@V)/(lam[:,None]+lam[None,:]))@V.T
    close(rho@Y+Y@rho,C,'unreduced Sylvester residual')
    c=C.reshape(d,-1)
    y=Y.reshape(d,-1)
    F=c@y.T
    close(F@u,u/2,'scalar mode')
    close(c[:,silent],np.zeros((d,len(silent))),'K on inactive charges')
    L=sparse.kronsum(sparse.csr_matrix(rho),sparse.csr_matrix(rho),format="csr")
    direct={}
    F_reduced=np.zeros_like(F)
    for vs,(signature,orbits,E) in sectors.items():
        R=E@L
        B=(R@E.T).toarray()
        D=E@c.T
        idx=list(vs)
        outside=sorted(set(range(d))-set(idx))
        close(D[:,outside],np.zeros((len(orbits),len(outside))),'target support')
        multiplicities=np.array(list(map(len,orbits)))
        close(R.toarray(),E.T.dot((B/multiplicities).T).T,'L invariance')
        close(y[idx],(E.T@((E@y[idx].T)/multiplicities[:,None])).T,'full optimal solution in orbit span')
        Dr=D[:,idx]
        F_reduced[np.ix_(idx,idx)]=Dr.T@solve(B,Dr,assume_a='pos')
        M=B-2*D@D.T
        z=rng.normal(size=len(orbits))+1j*rng.normal(size=len(orbits))
        W=(E.T@z).reshape(d,d)
        U=channel(W)@u
        val=np.vdot(u,channel(W.conj().T@W+W@W.conj().T)@u)-2*np.vdot(U,U)
        close(np.vdot(z,M@z),val,'direct f on complex W')
        direct[vs]=(orbits,M)
    close(F,F_reduced,'all unreduced transition directions')
    representatives=set()
    count=0
    if api is not None:
        for vs,raw,G in api(*sizes,amps):
            vs=tuple(sorted(map(int,vs)))
            assert vs in sectors,(sizes,vs)
            representatives.add(sectors[vs][0])
            count+=1
            orb,M=direct[vs]
            target=[tuple(sorted(int(i)*d+int(j) for i,j in orbit)) for orbit in raw]
            expected=[o for o in orb if o!=(0,)]
            assert Counter(target)==Counter(expected),(sizes,vs,'orbit mismatch',len(target),len(expected))
            ri=[orb.index(o) for o in target]
            if hasattr(G,'tolist'):G=G.tolist()
            close(np.array(G,dtype=float),M[np.ix_(ri,ri)],'tri matrix entries',1.e-11)
        assert representatives=={data[0] for data in sectors.values()},(sizes,'missing sectors')
    return count,len(representatives)

def main(api=None,other_t=None,polarize=False):
    global T
    total=Counter()
    for n in range(3,7):
        T=542/769 if n==3 or other_t is None else float(other_t)
        for a in range(n//3+1):
            for b in range(max(a,1),(n-a)//2+1):
                sizes=(a,b,n-a-b)
                support,sectors,silent=classes(sizes)
                points=[(2,3,7),(-11,4,9),tuple(map(int,rng.choice(np.arange(1,20),size=3,replace=False)))]
                if polarize:
                    points+=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1)]
                for amps in points:
                    cnt,unique=audit(sizes,amps,support,sectors,silent,api)
                    total['input_points']+=1
                    total['sector_checks']+=len(sectors)
                    total['api_matrices']+=cnt
                    total['unique_reps']+=unique
                total['patterns']+=1
                print('PASS',sizes,'sectors',len(sectors),'api reps',cnt,'unique',unique,'inactive units',len(silent),
                      'random',points[2],'t',T,flush=True)
    print(dict(total))
    print("Maximum errors divided by max(1, max absolute entry):",dict(errors))
if __name__=="__main__":
    if len(sys.argv)>1:
        import importlib.util
        path=Path(sys.argv[1]).resolve()
        sys.path.insert(0,str(path.parent))
        spec=importlib.util.spec_from_file_location('tri',path)
        module=importlib.util.module_from_spec(spec)
        sys.modules['tri']=module
        spec.loader.exec_module(module)
        opts=sys.argv[2:]
        polarize='--polarize' in opts
        if polarize:opts.remove('--polarize')
        assert len(opts)<=1
        if opts:
            t=Fraction(opts[0])
            def at_t(a,b,c,amplitudes):
                n=a+b+c
                if n==3:
                    yield from module.audit_sectors(a,b,c,amplitudes)
                    return
                for words,targets,orbits in module.charges(a,b,c):
                    A,d=module.gram(n,words,targets,orbits,t)
                    G=np.asarray(module.form(A,amplitudes).tolist(),dtype=float)/float(d)
                    yield targets,orbits,G
            main(at_t,t,polarize)
        else:
            main(module.audit_sectors,None,polarize)
    else:main()
