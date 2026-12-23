"""One-triple Hessian on a real normal slice, and the noise derivative at equality."""
from verify import *
from state import evalsys, poly
if not __debug__: raise RuntimeError('Assertions required')
def slope_check():
    raw=sum((mat(m)*coef for m,coef in zip(orbits,w,strict=True)),Mat(8,8))
    b=2*phi(raw)*a
    dh=evalsys([h,z]+w[:-1],poly())[2]
    slope=dh*2/3/((3+z*z)*dot(b,b))
    assert R('1.71')<slope<R('1.715')
    assert R('0.09639')<z<R('0.0964') and dot(flat(L),flat(L))<R('1.6')
    assert pd(R('.8')*eye(8)-K)
    print('contact slope',slope.str(16))

def normal(sign):
    ev=e[3]+e[5]+e[6]
    xs=([e[2]-e[1], e[4]-e[1], e[7]-e[1]*z, ev+e[0]*(2-z)] if sign==1
        else [ev-e[0]*(2+z)])
    assert abs(v[0,0])>R('0.00001') and abs(a[1,0])>R('0.5')
    ys=e[2:]
    colx=xs+[O]*len(ys)
    coly=[O]*len(xs)+ys
    r,s=cat(colx),cat(coly)
    base=T(r)*K*r-T(s)*F*r-T(r)*T(F)*s+T(s)*s/2
    J=[]
    for x,y in zip(colx,coly,strict=True):
        C=phi(x*T(a))
        G=C+sign*T(C)
        J.append(flat(phi(y*T(a)+sign*v*T(x))-G*L-L*G))
    J=cat(J)
    loss=base-T(J)*(left+right).solve(J)
    check(T(a)*r)
    assert pd(loss-T(r)*r*R('.0048'))
    print('sign',sign,'verified normal coefficient >= 0.0048, order',loss.nrows())
    return cat(xs),loss

def constants():
    # strict slack permits the neighborhood to be chosen by continuity
    assert num(Fr(172,100)*Fr(1,400))<R('.0048')
    assert num(Fr(172,100)*Fr(1,1024))<R('.0017')
    assert Fr(1,400)>Fr(1,1024)>Fr(1,40000)
    print('PASS 1/400 and 1/1024 local bounds, no explicit radius')

if __name__=='__main__':
    slope_check()
    for sign in [1,-1]:normal(sign)
    constants()
