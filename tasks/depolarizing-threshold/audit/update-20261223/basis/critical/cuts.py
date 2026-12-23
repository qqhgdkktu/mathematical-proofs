"""Interval checks for two explicit balls around noncritical products.
Proof uses the product majorant and the cubic estimate in the note.
"""
from verify import R, Mat, T, flat, cat, eye, mat, arr, h, kron, pd, normed, np, num, Fr
if not __debug__: raise RuntimeError("Enable assertions")


def channel(X):
    w=arr(X)
    d=len(w)
    for j in range(d.bit_length()-1):
        m=1<<j
        z=w.reshape(-1,2,m,d//(2*m),2,m)
        tmp=z[:,0,:,:,0,:]+z[:,1,:,:,1,:]
        z[:]=z*(1-2*h)
        for k in range(2):
            z[:,k,:,:,k,:]+=h*tmp
    return mat(w)


def ghz(n,delta,low):
    d=2**n
    e=[Mat(d,1,r) for r in eye(d).tolist()]
    b=normed(e[0]+e[-1])
    rho=channel(b*T(b))
    assert pd(rho-eye(d)*R(low))
    C=cat([Mat(d*d,1,channel(y*T(b)).entries()) for y in e])
    G=kron(rho,eye(d))+kron(eye(d),rho)
    F=T(C)*G.solve(C)
    assert pd((R('.5')-R(delta))*eye(d)+b*T(b)-F)
    print("PASS",n,"qubits, gap >",delta,"output minimum >",low)


def radius(m,low1,low2,delta):
    g=Fr(delta)
    b=2*Fr(low1)*Fr(low2)
    u=Fr(7,5)
    assert g<=Fr('0.01')
    # 2 sqrt(.69*u) + .002*u/2 < 2
    assert (2-Fr('.001')*u)**2>4*Fr('.69')*u
    z=u*b*g*g/(2*g+Fr('.005'))
    assert Fr(1,m*m-1)<z
    print("PASS radius 1/",m,"squared tangent limit",float(z))


if __name__=='__main__':
    ghz(1,'.0032','.147')
    ghz(2,'.0032','.125')
    ghz(3,'.0029','.0625')
    ghz(4,'.012','.0158')
    radius(245,'.125','.0625','.0029')
    radius(420,'.147','.0158','.0032')
