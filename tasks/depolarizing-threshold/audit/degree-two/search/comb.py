from face import *
from pivot import getbasis as pick
def load():
    q=np.load('labels.npz'); ix,u=q['ix'],q['u']
    c=Trial()
    return ix,u,c
def doctor(A,name):
    x=A.data
    R=[F(z).limit_denominator(100000) for z in np.random.default_rng(42).choice(x,min(len(x),20000))]
    d=math.lcm(*[w.denominator for w in R])
    if d>2**46:print(name,A.shape,A.nnz,'maxden',max(w.denominator for w in R),'bits',d.bit_length(),'first',R[:3]);return
    y=x*d; e=abs(y-np.rint(y))
    print(name,A.shape,A.nnz,'den',d, 'int',max(abs(y)),'err',max(e))
def gauge(A,a,b):
    H=tidy(A.tocsr()).tocoo();H.data*=b[H.col]/a[H.row];return H.tocsr()
def matrices():
    ix,u,c=load()
    U=c.M[ix][:,np.load('fullmeta.npz')['rr']]
    ind,_=pick(U,u);print('ind',len(ind))
    np.save('ind.npy',ind)
    P=gauge(U[ind]@U.T,u[ind],u)
    doctor(P,'S')
    sp.save_npz('SS.npz',P)
    for k in range(3):
        A=gauge(getattr(c,'Z'+str(k))[ix][:,ix],u,u)
        doctor(A,'gamma%d'%k)
        sp.save_npz('gamma%d.npz'%k,A)
    A=gauge(U[ind]@c.R[np.load('fullmeta.npz')['rr']][:,np.load('fullmeta.npz')['rr']]@U.T,u[ind],u)
    doctor(A,'all')
    sp.save_npz('all.npz',A)
    for k in range(4):
        t=np.load('rat%d.npz'%k)
        A=sp.csc_matrix((t['values'],t['indices'],t['indptr']),shape=(len(u),len(t['idx'])))
        A.data=np.array([float(F(x).limit_denominator(4096)) for x in A.data])
        A.eliminate_zeros()
        doctor(A,'K%d'%k)
        sp.save_npz('K%d.npz'%k,A)
if __name__=='__main__':matrices()
