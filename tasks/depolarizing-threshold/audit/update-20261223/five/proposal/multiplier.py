from evolve import *
def lift(C,coef,kind='all'):
 h=C.tup
 assert kind=='all'
 e=np.trace(B,axis1=1,axis2=2)
 v=np.prod(e[h],axis=1)
 for ids in [h,tr[h]]:
    w=5-np.array([scalar[j][b] for j,_,b in labels],int)[ids].sum(axis=1)
    v+=np.prod(e[ids],axis=1)*.5*np.r_[0,coef[2:6],0][w]
    k=6
    for z in [(0,3),(1,3),(3,4)]:
        s=swap(*z)
        p=B.reshape(42,-1)@s.ravel()
        X,Y=e[ids],p[ids]
        g=[1.,0.,0.,0.,0.,0.]
        for j in range(5):
            for i in range(j+1,0,-1):g[i]=g[i]*X[:,j]+g[i-1]*Y[:,j]
            g[0]=g[0]*X[:,j]
        for j in range(1,3 if z==(3,4) else 6):
            v+=.5/float(math.comb(5,j))*g[j]*coef[k:k+5][w-1];k+=5
    assert k==66
 extra=dict(conditioned(C,None,True))
 return C.MT@(v*C.weights)+np.array(coef[66:])@np.stack([extra[k] for k in keys])
if __name__=='__main__':
 C=Trial()
 for name in sys.argv[1:]:
    a=np.load(name+'.npz');x=lift(C,a['u'])
    print(name,C.extrema(x,0),-C.extrema(-x,0),C.extrema(x,0)-1,flush=True)
