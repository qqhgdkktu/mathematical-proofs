from psd import *
from scipy import linalg as sl
def make():
    M=np.load('Ktr2.npy')
    H=np.zeros_like(M)
    for i,j in it.product(range(3),repeat=2):
        vs=[(r,s) for r in range(sizes[i]) for s in range(sizes[j]) if not scalar[i][r] and not scalar[j][s]]
        a=np.array([[labels.index((i,r,t)) for t,u in vs] for r,s in vs])
        b=np.array([[labels.index((j,s,u)) for t,u in vs] for r,s in vs])
        w,V=np.linalg.eigh(M[a,b]);N=V[:,w<1e-8];P=N@N.T
        H[a,b]=P*math.sqrt((2*i+2)*(2*j+2))
    t=np.sqrt(NN:=np.array([np.sum(high[j][a]**2)*np.sum(high[j][b]**2) for j,a,b in labels]))
    # rawB/60 is unnormalized, norm t*sqrt(ds)
    x=H/(t[:,None]*t[None,:])/np.sqrt(ds[:,None]*ds[None,:])
    y=[F(float(z)).limit_denominator(10**6) for z in x.ravel()]
    d=math.lcm(*(z.denominator for z in y))
    print(d,np.max(abs(x.ravel()-np.array(list(map(float,y))))), max(z.denominator for z in y))
    out=[z.numerator*(d//z.denominator) for z in y]
    print('nonzero',len([i for i in out if i]))
    Path('pair.json').write_text(json.dumps([d,out]))
if __name__=='__main__':make()
