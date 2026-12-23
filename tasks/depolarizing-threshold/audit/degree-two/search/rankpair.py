from pairface import *
c=Trial()
for k in [0,1,2,3]:
 S=sp.load_npz(f"fS{k}.npz");id0=lowmask(c,[1,2])(unit(c,k),k//2)
 C=(c.M if k<2 else c.LT); ix=np.load('labels.npz')['ix'];L=(C@(id0-S@(S.T@id0)))[ix]/c.weights[ix]
 h=np.load('labels.npz')['h']
 ids=np.flatnonzero([not scalar[j][r] and not scalar[j][s] for j,r,s in labels])
 d=np.einsum('iab,ab->i',B,np.kron(np.outer(J.ravel(),J.ravel())/2,np.eye(8)))
 X=np.zeros((42,42))
 for w,v in zip(h,L):
    y=w[np.isin(w,ids)]
    if len(y)!=2 or v==0:continue
    ix=w[~np.isin(w,ids)]
    val=v*np.prod(d[ix])*6/math.prod(math.factorial(m) for m in Counter(ix).values())
    X[y[0],y[1]]+=val
    if y[0]!=y[1]:X[y[1],y[0]]+=val
    p,q=sorted(tr[y]);r0=sorted(tr[ix])
    if (p,q)==tuple(y) and r0==list(ix):continue
    X[p,q]+=val
    if p!=q:X[q,p]+=val
 np.save('Ktr%d.npy'%k,X)
 print('label',k)
 for i,j in it.combinations_with_replacement(range(3),2):
    vs=[(r,s) for r in range(sizes[i]) for s in range(sizes[j]) if not scalar[i][r] and not scalar[j][s]]
    Y=np.array([[X[labels.index((i,r,t)),labels.index((j,s,u))] for t,u in vs] for r,s in vs])
    print(i,j,vs,sum(np.linalg.eigvalsh(Y)>1e-8),np.where(abs(Y.diagonal())<1.e-9)[0],flush=True)
