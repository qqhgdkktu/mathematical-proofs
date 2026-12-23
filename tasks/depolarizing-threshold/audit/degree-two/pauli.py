"""Recompute the target using real Pauli matrices, and multiplicity coordinates via highest weights."""
from endpoint import *
from identity import sumfrac,shrink
from psd import inputs
import sys,time
if not __debug__:raise RuntimeError('Assertions required')
def spin_check():
    # Test the matrix units in the entire local Hilbert space.
    C=rawB.reshape(42,-1)
    assert np.array_equal(C@C.T,np.diag(ds*N))
    assert np.array_equal(sum(rawB[i]*(10800//math.isqrt(int(N[i]))) for i,(j,a,b) in enumerate(labels) if a==b),10800*np.eye(32,dtype=int))
    for k,(j,a,b) in enumerate(labels):
        assert np.array_equal(rawB[k].T,rawB[tr[k]])
        assert np.array_equal(S23@rawB[k],(-1)**odd[j][a]*rawB[k])
        assert np.array_equal(swap(0,1)@rawB[k],(-1)**scalar[j][a]*rawB[k])
        for h,(r,c,d) in enumerate(labels):
            m=rawB[k]@rawB[h]
            if j==r and b==c:assert np.array_equal(m,math.isqrt(int(N[labels.index((j,b,b))]))*rawB[labels.index((j,a,d))])
            else:assert not np.any(m)
    print('PASS 42 matrix units')
def encode(M):
    H=np.array(M,dtype=object).reshape(-1,32,32)
    rows=[];den=[]
    for j,r,c in labels:
        a,b=high[j][r],high[j][c]
        den.append(int(a@a)*int(b@b))
        rows.append(a@H@b)
    d=math.lcm(*den)
    x=np.array([v*(d//k) for v,k in zip(rows,den)],object)
    assert np.array_equal(x.T@rawB.reshape(42,-1).astype(object),60*d*H.reshape(-1,1024))
    return shrink(x,d)
def alternative(h):
    matrices=[np.eye(2,dtype=int),E[1]+E[2],J,E[0]-E[3]]
    A=np.zeros((3,2,32,32),int)
    for i,P in enumerate(matrices):
        for j,Q in enumerate(matrices):
            a=(P@J.T).ravel()
            b=(Q@J.T).ravel()
            H=kron(np.outer(a,b),P.T@Q,I,I)
            s=-1 if i*j!=0 and i!=j else 1
            r=int(i!=j);w=int(i>0)+int(j>0)
            # Units are (1, sqrt(2)) with a common denominator of eight.
            A[0,r]+=(2-r)*H
            A[1,r]+=s*(2-r)*H
            A[2,w%2]+=(2 if w==0 else 1)*H
    C,d=encode(A);C=C.reshape(42,3,2)
    a=np.ones((len(h),3),object);b=0*a
    for i in reversed(range(5)):
        U=C[h[:,i]];u=U[:,:,0];v=U[:,:,1]
        a,b=a*u+2*b*v,a*v+b*u
    f=lambda y:y[:,0]+y[:,1]-2*y[:,2]
    a,b=f(a),f(b)
    for r in [1,2]:
        keep=np.sum(np.array([not scalar[t[0]][t[r]] for t in labels])[h],axis=1)==1
        a[keep],b[keep]=b[keep]*2,a[keep].copy()
    assert not np.any(b)
    return shrink(a,(8*d)**5)
def other_spin(bits):
    # Computational-basis action of J times partial transpose times J^T.
    m=sum(1<<(4-i) for i in bits)
    i,j=np.indices((32,32));d=(i^j)&m
    sign=np.array([(-1)**k.bit_count() for k in range(32)])
    return rawB[:,i^d^m,j^d^m]*sign[d]
def evaluate(h,local,term):
    x,t=term
    g,d=encode(local);g,d=shrink(g,d*60)
    k={tuple(map(int,a)):int(v) for a,v in zip(h,x)}
    k.update({tuple(sorted(map(int,tr[a]))):int(v) for a,v in zip(h,x)})
    cols=[[(i,int(z)) for i,z in enumerate(row) if z] for row in g]
    out=[]
    for i,j,p,q,r in h:
        s=0
        for a,w in cols[i]:
            for b,v in cols[j]:
                c0=w*v
                for c,z in cols[p]:
                    c1=c0*z
                    for y,u in cols[q]:
                        c2=c1*u
                        for f,l in cols[r]:s+=c2*l*k.get(tuple(sorted((a,b,c,y,f))),0)
        out.append(s)
    return shrink(np.array(out,object),t*d**5)
def verify(file):
    start=time.time()
    spin_check()
    h,xs=inputs(file)
    a,d=alternative(h)
    A,D=target_Q(h)
    assert np.array_equal(a*D,A*d)
    print('PASS Pauli target',len(a))
    terms=[(-a,d),xs[0]]
    for x,b in zip(xs[1:],[(2,3,4),(2,),(3,4)],strict=True):
        M=other_spin(b)
        assert np.array_equal(M,spin(rawB,b))
        terms.append(evaluate(h,M,x))
    y=sumfrac(*terms)
    # Symmetrize by swapping the first and *third* replica.
    V=swap(2,4)
    summands=[y]
    for M,k in [(V@rawB,2),(rawB@V,2),(V@rawB@V,4)]:
        u,v=evaluate(h,M,y)
        summands.append((k*u,v))
    w,r=sumfrac(*summands)
    assert not np.any(w)
    print('PASS direct tensor sums and other symmetrizer',len(w),'time',round(time.time()-start,1))
if __name__=='__main__':verify('certificate.json.gz')
