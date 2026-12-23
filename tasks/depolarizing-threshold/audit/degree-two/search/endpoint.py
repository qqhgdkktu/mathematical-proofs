"""Rational representation of the kernel at t = 1/sqrt(2)."""
from local import *
def words():
    h=np.array(list(it.combinations_with_replacement(range(42),5)),np.int16)
    for k in (1,2):
        a,b=[np.array([P[r[0]][r[k]] for r in labels])[h] for P in [scalar,odd]]
        h=h[(a.sum(axis=1)>=3)&(a.sum(axis=1)<=4)&(b.sum(axis=1)%2==0)]
    h=h[[tuple(w[::-1])<=tuple(sorted(tr[w],reverse=True)) for w in h]]
    assert len(h)==9046
    return h
def encode_R(L):
    # coordinate of a 32 by 32 kernel in rawB/60
    den=N*ds//3600
    d=math.lcm(*map(int,den))
    a=(np.asarray(L,dtype=object).reshape(-1,1024)@rawB.reshape(42,-1).astype(object).T)*(d//den).astype(object)
    assert np.array_equal(a@rawB.reshape(42,-1),3600*d*np.asarray(L,dtype=object).reshape(-1,1024))
    return a,60*d
def target_Q(h):
    x=np.arange(4); Id=np.eye(2,dtype=int)
    def channels(t):
        def T(F):return 2*t*F+(1-t)*np.trace(F)*Id
        B0=np.zeros((3,8,8),int)
        for i,j in it.product(x,repeat=2):
            A,C=E[i],E[j]
            B0[:,2*i:2*i+2,2*j:2*j+2]=[2*T(A.T@C),2*T(C@A.T),T(A).T@T(C)]
        U=kron(Id,J,Id,Id,Id)
        return U@np.kron(B0,np.eye(4,dtype=int))@U.T
    z,y,x=map(channels,[0,1,-1])
    C,d=encode_R(np.stack([2*z+y+x,y-x]))
    C=C.reshape(2,3,42)
    a=np.ones((3,len(h)),object);b=0*a
    for i in h.T:
        u,v=C[:,:,i]
        a,b=a*u+2*b*v,a*v+b*u
    l,r=[np.array([scalar[j][k[m]] for k in labels for j in [k[0]]])[h].sum(axis=1)==4 for m in (1,2)]
    def total(a):return a[0]+a[1]-2*a[2]
    p,w=total(a),total(b)
    assert not np.any(w[l==r]) and not np.any(p[l!=r])
    return np.where(l==r,p*(1+(l&r).astype(int)),2*w), (16*d)**5
