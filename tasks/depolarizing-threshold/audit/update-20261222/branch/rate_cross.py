"""Finite-difference diagnostic on the optimized physical three-site quantity."""
from rate import normal, a, q, np
from schur import schur, unit
if not __debug__:raise RuntimeError('Assertions required')
def array(x):return np.asarray(x.tolist(),float)
def modes(sign):
    X,H=map(array,normal(sign))
    k=X.shape[1]
    return (X if sign==1 else 1j*X),H[:k,:k]-H[:k,k:]@np.linalg.solve(H[k:,k:],H[k:,:k])
if __name__=='__main__':
    b=array(a).ravel()
    t=1-4*float(q)/3
    r=np.random.default_rng(1086)
    (xr,mr),(xi,mi)=map(modes,[1,-1])
    errs=[]
    def f(u):return schur(unit(u),t)[0]
    for v in [*np.eye(5),*r.normal(size=(15,5))]:
        x=xr@v[:4]+xi@v[4:]
        pred=(v[:4]@mr@v[:4]+v[4:]@mi@v[4:]).item()/np.vdot(x,x).real
        x=unit(x)
        def approx(h):return (f(b+h*x)+f(b-h*x)-2*f(b))/(2*h**2)
        direct=(4*approx(.002)-approx(.004))/3
        errs.append(abs(direct-pred))
    err=abs((schur(b,t-4e-6/3)[0]-schur(b,t+4e-6/3)[0])/2e-6-1.714898844765427)
    print('20 normal tests max absolute error',max(errs),'noise derivative error',err)
    assert max(errs)<1e-8 and err<1e-8
