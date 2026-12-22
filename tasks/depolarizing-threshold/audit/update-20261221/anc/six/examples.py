"""Small six-site test vectors. Only their ray matters."""
from interval import *
def vector(c,a,b,e,h):
    w=np.array([0,a+1j*b,c,0,c,0,0,e+1j*h],complex)
    v=np.zeros((8,8),complex)
    v[:,0]=w
    v[:,7]=w.conj()
    return v.ravel()
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    assert q.contains(root()[0])
    ctx.prec=160
    for v,l,r,f in [((221,221,-8,21,0),'.49999735343','.49999735344','.00001'),
                    ((227,226,-26,22,-1),'.49997378285','.49997378287','.0001'),
                    ((4314,4312,-156,416,-5),'.49999740047','.49999740049','.00001'),
                    ((4396,4239,-1284,448,-45),'.49982257895','.49982257897','.00065')]:
        print('integer ray',v,'required gain',f,flush=True)
        check(vector(*v),l,r,f)
