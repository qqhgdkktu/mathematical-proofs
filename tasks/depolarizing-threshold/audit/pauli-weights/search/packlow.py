"""Pack a low-degree iterate. Rounding is checked by check/degree.py."""
from low import *
import gzip, json

def pack(src,path):
    a=np.load(src+'.npz')
    assert list(a['keep'])==[1,2]
    c=Trial()
    q=F(str(a['q'].item()))
    x=[a['p'+str(j)] for j in range(4)]
    project=lowmask(c,[1,2])
    U=project(c.I)
    y=project(c.target(float(q)))-c.adj((x[0]*0,*x[1:]))
    m=c.extrema(y+c.I-U,0)
    small=q==F('.21966992')
    floor=F('1e-10') if small else F('1e-8')
    print('q',q,'min',m,'floor',floor,flush=True)
    assert m>float(floor)+(1.e-10 if small else 1.e-9)
    d=2**110
    den=np.sqrt((N*ds).astype(float))[c.tup].prod(axis=1)*c.weights
    diag=c.weights*np.trace(B,axis1=1,axis2=2)[c.tup].prod(axis=1)
    data={'weights':[1,2],'floor':str(floor),'q':str(q),'den':d}
    for key,v in zip('QZD',[c.M@x[1],c.LT@x[2],c.LT@x[3]],strict=True):
        data[key]=list(map(int,np.rint((v+diag*2.**(-38 if small else -32))*float(d)/den)))
    Path(path).write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':pack(*sys.argv[1:3])
