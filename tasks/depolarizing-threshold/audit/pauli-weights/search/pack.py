"""Pack a floating iterate. Only the separate integer checker can accept it."""
from anova import *
import gzip, json
def pack(src,path,order,floor):
    a=np.load(src+'.npz')
    c=Trial()
    lam=F(str(a['lam'].item()))
    q=F(str(a['q'].item()))
    x=[a['p'+str(j)] for j in range(4)]
    term=(energy(c,float(q),order)-energy(c,float(q),order+1)
          if order>0 else projw(c,-order)-projw(c,1-order))
    g=c.target(float(q))+float(lam)*term
    y=g-c.adj((x[0]*0,*x[1:]))
    m=c.extrema(y,0)
    print('min',m,'floor',floor,flush=True)
    assert m>float(floor)+1.e-8
    d=2**110
    den=np.sqrt((N*ds).astype(float))[c.tup].prod(axis=1)*c.weights
    diag=c.weights*np.trace(B,axis1=1,axis2=2)[c.tup].prod(axis=1)
    data={'order':order,'lam':str(lam),'floor':str(floor),'q':str(q),'den':d}
    for key,v in zip('QZD',[c.M@x[1],c.LT@x[2],c.LT@x[3]],strict=True):
        data[key]=list(map(int,np.rint((v+diag*2.**(-32))*float(d)/den)))
    Path(path).write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':pack(*sys.argv[1:3],int(sys.argv[3]),F(sys.argv[4]))
