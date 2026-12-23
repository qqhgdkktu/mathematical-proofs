from endpoint import *
from scipy.sparse import load_npz
from flint import fmpz_mat
import time,os,gzip,json
from functools import reduce
from itertools import accumulate
start=time.time()
def info(*a):print(round(time.time()-start,2),*a,flush=True)
def simplify(a,d):
 k=reduce(math.gcd,a,d)
 return a//k,d//k
class Op:
 def __init__(self,name,den):
    a=load_npz(name+'.npz').tocsr()
    self.d=den;self.shape=a.shape
    self.data=np.rint(a.data*den).astype(np.int64).astype(object)
    assert np.max(abs(a.data*den-self.data))<.01
    self.ix=a.indices; self.ptr=a.indptr
    self.sel=np.flatnonzero(np.diff(a.indptr))
    self.i=self.ptr[self.sel]
 def __call__(self,v):
    x,d=v
    out=np.zeros(self.shape[0],object)
    out[self.sel]=np.add.reduceat(self.data*x[self.ix],self.i)
    return simplify(out,d*self.d)
def add(a):
 d=math.lcm(*[t for _,t in a])
 return simplify(sum(x*(d//t) for x,t in a),d)
def fix():
 K=[Op('K'+str(j),den) for j,den in enumerate([3600,5184,11520,423360])]
 S=Op('SS',2304);All=Op('all',116640000)
 G=[Op('gamma'+str(j),den) for j,den in enumerate([16402500,531441,59049])]
 def apply(k,v):
    y=K[k](v)
    if k>=2:
        for B in G:y=B(y)
    return [S,All][k%2](y)
 def full(y,d):
    return add([apply(i,(v,d)) for i,v in enumerate(np.split(y,offset[1:-1]))])
 sel=np.load('pivot.npz')
 r,j=sel['r'],sel['j']
 t=S(target_Q(words()))
 d=2**90
 y=np.array([round(f*d) for f in np.load('system.npz')['y']],object)
 offset=list(accumulate([0]+[k.shape[1] for k in K]))
 b,e=full(y,d); b,e=add([t,(-b,e)])
 info('RHS',max(abs(b/e)),e.bit_length())
 # columns
 mat=[]; ds=[]
 for z,h in enumerate(j):
    k=np.searchsorted(offset,h,side='right')-1
    v=np.zeros(K[k].shape[1],object);v[h-offset[k]]=1
    a,l=apply(k,(v,1))
    mat.append(a[r]);ds.append(l)
    if z%200==0:info(z,k,len(a),l)
 m=np.array(mat,object).T
 info('matrix',m.shape,sum(x!=0 for x in m.ravel()),max(abs(m.ravel())).bit_length(),max(ds).bit_length())
 X=fmpz_mat(m.tolist());B0=fmpz_mat(b[r].reshape(-1,1).tolist())
 sol=X.solve(B0)
 info('solve')
 raw=[F(int(x.numerator)*l,int(x.denominator)*e) for x,l in zip(sol.entries(),ds)]
 D=math.lcm(d,*(v.denominator for v in raw))
 y*=D//d
 y[j]+=np.array([v.numerator*(D//v.denominator) for v in raw],object)
 info('den bit',D.bit_length(), 'delta',max(abs(float(x)) for x in raw))
 p,m=full(y,D)
 err=p*t[1]-t[0]*m
 info('remaining',np.count_nonzero(err),max(abs(err)/(m*t[1])))
 assert not np.any(err)
 res=[]
 for i,v in enumerate(np.split(y,offset[1:-1])):
    a,l=K[i]((v,D))
    info('output',i,l.bit_length(),np.count_nonzero(a))
    res.append([l,a.tolist()])
 Path('certificate.json.gz').write_bytes(gzip.compress(json.dumps(res,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':fix()
