from comb import *
def build():
    ind=np.load('ind.npy');u=np.load('labels.npz')['u']
    F=np.load('fullmeta.npz');c=Trial()
    M=c.M[np.load('labels.npz')['ix']][:,F['rr']]
    U=M[ind].toarray()
    print('cond',np.linalg.cond(U))
    T=M[ind]@F['T']/u[ind]
    X=np.load('du3.npz')['X'];g=[];Ys=[];pos=0
    for k in range(4):
        H=sp.load_npz('K%d.npz'%k);idx=np.load('rat%d.npz'%k)['idx']
        A=sp.load_npz('physical%d.npz'%k)
        y=X[pos:pos+A.shape[1]]
        t=A[idx]@y/u[idx]
        print(k,'basis err',np.linalg.norm(A@y-(H@t)*u),'scale',min(t),max(t))
        pos+=len(t)
        Ys.append(t)
        if k>=2:
            for j in [0,1,2]:H=sp.load_npz('gamma%d.npz'%j)@H
        Z=tidy(sp.load_npz(['SS.npz','all.npz'][k%2])@H)
        g.append(Z)
        print('size',Z.shape, Z.nnz,'nnz columns',np.percentile(Z.getnnz(axis=0),[0,25,50,75,100]),flush=True)
    A=sp.hstack(g).tocsr()
    y=np.concatenate(Ys)
    print('cumulative physical error',np.linalg.norm((A@y-T)*u[ind]))
    np.savez('system.npz',y=y,T=T,U=U,rows=u[ind])
    sp.save_npz('matrix.npz',A)
    for i in [1,2,4]:
        M=sp.hstack(g[:i])
        D=(M@M.T).toarray()
        h=np.sqrt(np.maximum(np.diag(D),1e-20))
        w=sl.eigvalsh(D/h[:,None]/h[None,:])
        print(i, sum(w>1.e-10),w[w>1.e-10][:4])
if __name__=='__main__':build()
