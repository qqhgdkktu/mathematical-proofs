from map import *
import am
def input_dirs(C,q):
    g,D,ids=directions2(C,q,'all')
    A,Y=am.matrices(C,q)
    Q,R=la.qr(np.column_stack((g,D.T)),mode='economic')
    L=A.toarray()
    H=L-Q@(Q.T@L)
    _,r,idx=la.qr(H,mode='economic',pivoting=True)
    k=np.count_nonzero(abs(r.diagonal())>1e-8)
    print('new input directions',k,idx[:k],flush=True)
    return np.column_stack((D.T,L[:,idx[:k]])),Y[:,idx[:k]].toarray(),idx[:k]
