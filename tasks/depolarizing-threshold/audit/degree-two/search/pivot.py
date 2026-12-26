from rational import *
def simple(H,r,style):
 n=len(H)
 K=H.copy(); chosen=[]
 for j in range(r):
    d=np.diag(K)
    valid=d>max(max(d)*.002,1.e-7)
    if style=='first':i=np.argmax(valid)
    elif style=='last':i=n-1-np.argmax(valid[::-1])
    else:
        degree=np.sum(abs(K)>1.e-7,axis=0)
        i=np.argmin(np.where(valid,degree-.001*d,1.e9))
    chosen.append(i)
    K-=np.outer(K[:,i]/K[i,i],K[i,:])
 return np.asarray(chosen)
def getbasis(T,u,alpha=0):
    Q=(T@T.T).tocsr()
    Q.data[abs(Q.data)<1e-8]=0;Q.eliminate_zeros()
    p=sp.csgraph.connected_components(Q,directed=False)[1]
    out=[];row=[];col=[];ind=[]
    for i in np.flatnonzero(np.bincount(p)>0):
        S=np.flatnonzero(p==i)
        if len(S)==1:
            if Q[S[0],S[0]]>.5:row.append(S[0]);col.append(len(ind));out.append(1.);ind.append(S[0])
            continue
        H=Q[S][:,S].toarray()
        r=int(np.rint(np.trace(H)))
        assert np.max(abs(H@H-H))<1e-6
        # choose a nonsingular set
        perm=simple(H,r,sys.argv[1])
        Y=la.solve(H[np.ix_(perm,perm)],H[perm,:],assume_a='pos').T
        M=Y*u[S[perm]][None,:]/u[S,None]
        a,b=np.nonzero(abs(M)>1e-7)
        row.extend(S[a]);col.extend(len(ind)+b);out.extend(M[a,b]);ind.extend(S[perm])
    assert len(ind)==T.shape[1],(len(ind),T.shape[1])
    return np.array(ind),sp.csc_matrix((out,(row,col)),shape=T.shape)
def probe(k,alpha=0):
    T=sp.load_npz('physical%d.npz'%k);u=np.load('labels.npz')['u']
    ind,X=getbasis(T,u,alpha)
    data=X.data; t=time.time()
    R=[F(x).limit_denominator(10000) for x in data]
    D=np.array([v.denominator for v in R]);err=abs(np.array([float(x) for x in R])-data)
    print(k,'alpha',alpha,'entries',len(R),'den',np.percentile(D,[0,50,80,95,99,100]),'err',np.percentile(err,[70,90,99,100]),'bad',sum(err>1e-7),flush=True)
    mask=np.flatnonzero(err>1.e-7)
    if len(mask):print([data[j].item() for j in mask[:8]])
    np.savez('rat%d.npz'%k,idx=ind,values=data,indices=X.indices,indptr=X.indptr)
if __name__=='__main__':
    for k in range(4):probe(k,0)
