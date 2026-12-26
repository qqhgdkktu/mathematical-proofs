from face import *
def pair_coeff(t,h,c):
 L=np.array([[0,0],[1,0]]);Z=np.diag([1,-1]);I=np.eye(2)
 U=np.kron(I,J)
 z=t
 W=(np.kron(L,I)+z*np.kron(I,L.T))*(1+z*z)+2*z*(z*np.kron(L,Z)-np.kron(Z,L.T))
 w=(W.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4))
 a=U@w@U.T; u=np.diag([1.,z])
 for i in range(3):a=np.kron(a,u if not ([0,7,1,6][h]>>i&1) else J@u@J.T)
 a/=np.linalg.norm(a)
 M=np.einsum('iab,bc->iac',B,a)
 Q=M.reshape(42,-1)@np.einsum('ab,ibc->iac',a,B).reshape(42,-1).T
 return Q+Q.T
def coeff(h,c):
 ps=[0,.18,.45,.75,1,1.3,2.1,4,10]
 C=sum(pair_coeff(z,h,c) for z in ps)
 d=np.einsum('iab,ab->i',B,np.kron(np.outer(J.ravel(),J.ravel())/2,np.eye(8)))
 z=c.tup
 U=0
 for i,j in it.combinations(range(5),2):
    U+=C[z[:,i],z[:,j]]*np.prod([d[z[:,k]] for k in range(5) if k!=i and k!=j],axis=0)
 return U*c.weights
def span2(c,h):
 proj=lowmask(c,[1,2])
 vec=(c.MT if h<2 else c.L)@coeff(h,c)
 P=proj(unit(c,h),h//2)
 runs=[]; dim=[]; scale=[];sel=[];arr=[]
 lows=[];deg=[]
 for b in c.bs[h//2]:
    a=c.wt[h//2][b[0].start]
    A=extract(P,b)/a; K=extract(vec,b)/a
    w=np.flatnonzero(A.diagonal()>.5)
    if not len(w):continue
    ix=np.ix_(w,w)
    e,m=np.linalg.eigh(K[ix])
    lows.extend(e[e>1.e-10]);deg.extend(e[e<=1.e-10])
    R=m[:,e<1.e-10];V=np.zeros((len(K),R.shape[1]))
    V[w]=projector_basis(R@R.T)
    if V.shape[1]:
        dim.append(V.shape[1]);scale.append(a)
        runs.append(symmap(V))
        sel.extend(range(b[0].start,b[0].stop))
        arr.append((V,b))
 print('P',h,min(lows),max(lows),max(abs(x) for x in deg), 'removed',len(lows),flush=True)
 L=sp.block_diag(runs,format='csr')
 S=sp.coo_matrix(L);S=sp.csr_matrix((S.data,(np.array(sel)[S.row],S.col)),shape=(len(vec),L.shape[1]))
 assert sp.linalg.norm(S.T@S-sp.eye(S.shape[1]))<1e-8
 return S,np.asarray(dim),np.asarray(scale),arr
def prep():
 c=Trial()
 select=lowmask(c,[1,2])
 h=c.tup
 l,r=[np.isin(np.array([not scalar[j][row[k]] for row in labels for j in [row[0]]])[h].sum(axis=1),[1,2]) for k in (1,2)]
 sel=l&r
 rr=np.flatnonzero(c.M[sel].power(2).sum(axis=0).A1>.5)
 U=c.M[sel][:,rr];R=c.R[rr][:,rr]
 V=U
 for j in range(3):V=tidy(getattr(c,'Z'+str(j))[sel][:,sel]@V)
 V=tidy(c.L[:,sel]@V)
 Im=[sp.eye(len(rr),format='csr'),R,V,tidy(V@R)]
 outs=[]
 for k in range(4):
    S,d,t,arr=span2(c,k)
    M=S[rr] if k<2 else S
    a=tidy(Im[k].T@M)
    print(k,'shape',a.shape,'nonzeros',a.nnz,'dim maximum',max(d),flush=True)
    maskD=blocks(np.column_stack([d,d]),0)
    print(' wtI ',np.linalg.norm(S.T@unit(c,k)),flush=True)
    outs.append((a,d,t,S))
 A=tidy(sp.hstack([x[0] for x in outs]))
 D=(A@A.T).toarray()
 n,p=sp.csgraph.connected_components(sp.csr_matrix(tiny(D)),directed=False)
 e,W=sl.eigh(D)
 print('component size',n, np.sort(np.bincount(p))[-12:])
 print('eigs',sum(e<1e-7),e[e>1e-7][:10],e[-2:],len(np.unique(np.round(e,6))))
 q=.75*(1-1/np.sqrt(2))
 os.environ["WT"]="1.4142135623730951,1,1,1,1"; T=metric(c)(c.target(q))[rr]
 print('target err',np.linalg.norm(T@W[:,e<1.e-7]), 'norm',np.linalg.norm(T))
 w=projw(c,1)[rr]-projw(c,2)[rr]
 I2=projw(c,2)[rr]
 print('weight kernel residual',np.linalg.norm(w@W[:,e<1.e-7]),np.linalg.norm(I2@W[:,e<1.e-7]))
 np.savez('pairmeta.npz',rr=rr,T=T,n1=w,n2=I2,dims=np.array([len(x[1]) for x in outs]),d=np.concatenate([x[1] for x in outs]),scale=np.concatenate([x[2] for x in outs]),ident=np.concatenate([x[3].T@unit(c,k) for k,x in enumerate(outs)]),pinv=(W[:,e>1e-7]/e[e>1e-7])@W[:,e>1e-7].T)
 sp.save_npz('pairA.npz',A)
 for i,x in enumerate(outs):sp.save_npz('pS%d.npz'%i,x[3])
if __name__=='__main__':prep()
