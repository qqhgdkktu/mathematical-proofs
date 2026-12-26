from pairdual import *
def refine(tag='pair',src='du2',next='full'):
 a=np.load(tag+'meta.npz'); A=sp.load_npz(tag+'A.npz').tocsr()
 d,wt,I,T,P=[a[k] for k in ['d','scale','ident','T','pinv']]
 bs=groups(d);D=np.load(src+'.npz')
 z=D['rr'];z/=np.linalg.norm(z)
 x=A.T@z
 out=[];K=[];w=[];new=[]
 for h,ids in enumerate(np.split(np.arange(len(bs)),np.cumsum(a['dims'])[:-1])):
    runs=[]
    for i in ids:
        e,q=np.linalg.eigh(extract(x,bs[i])/wt[i])
        if max(e)>1.e-7:
            t=q[:,e<1.e-7]
            W=projector_basis(t@t.T)
            # discard roundoff outside the support
            W=sl.qr(np.where(abs(W)>2.e-8,W,0.),mode='economic')[0]
        else:W=np.eye(d[i])
        if W.shape[1]:K.append(W.shape[1]);w.append(wt[i])
        runs.append(symmap(W))
    B0=sp.block_diag(runs,format='csr');out.append(B0)
    new.append(len(K)-sum(new))
    S=sp.load_npz(tag[0]+'S%d.npz'%h)
    sp.save_npz(next[0]+'S%d.npz'%h,tidy(S@B0))
 S=sp.block_diag(out,format='csr')
 M=tidy(A@S)
 D=(M@M.T).toarray()
 e,Q=sl.eigh(D)
 print('eigs',sum(e<1.e-7),e[e>1.e-7][:7],e[-2:],'err',np.linalg.norm(T@Q[:,e<1.e-7]),flush=True)
 np.savez(next+'meta.npz',rr=a['rr'],T=T,n1=a['n1'],n2=a['n2'],dims=np.asarray(new),d=np.asarray(K),scale=np.asarray(w),ident=S.T@I,pinv=(Q[:,e>1e-7]/e[e>1e-7])@Q[:,e>1e-7].T)
 sp.save_npz(next+'A.npz',M)
if __name__=='__main__':refine(*sys.argv[1:])
