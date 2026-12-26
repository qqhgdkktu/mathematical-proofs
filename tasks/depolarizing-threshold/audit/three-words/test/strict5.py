"""Exact interval comparison of second variations at q=11/50.
Assumes verify.py, in particular its enclosure of z+ and the simple PSD kernel.
"""
from flint import arb,arb_mat,ctx
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=220
t=arb(53)/75
z=arb(1386095722861,1)/2000000000000
a={1:arb(1),2:arb(1),4:arb(1),7:z}
def mat(n,I,J,v,w):
    # W_p=P_p^T, p=(x,y). Only <v,P_{p xor q} w> enters.
    def wt(p):return (p[0]|p[1]).bit_count()
    def s(i,j):return (-1)**(int(i&j).bit_count())
    def val(i,j):
        k=(i[0]^j[0],i[1]^j[1])
        l=s(k[1],j[0]);r=s(j[1],k[0])
        m=sum(s(k[1],b)*w[b]*v.get(b^k[0],0) for b in w)
        return m*((l+r)*t**wt(k)-2*l*t**(wt(i)+wt(j)))
    return arb_mat([[val(i,j) for j in J] for i in I])
odd=[(x,y) for x in range(8) if x.bit_count()%2 for y in range(8)]
even=[(x,y) for x in range(8) if not x.bit_count()%2 for y in range(8) if x or y]
flip=[(8+x,y) for x in range(8) if not x.bit_count()%2 for y in range(16)]
assert odd[0]==(1,0) and len(odd)==32 and len(even)==31 and len(flip)==64
def solve(A,b):
    # Approximate inverse as preconditioner only.
    T=arb_mat([[A[i,j].mid() for j in range(A.ncols())] for i in range(A.nrows())]).inv()
    return (T*A).solve(T*b)
v=solve(mat(3,odd[1:],odd[1:],a,a),-mat(3,odd[1:],odd[:1],a,a))
W=arb_mat([[1]]+v.tolist())
def gain(n,S,b):
    H=mat(n,S,S,a,a)
    c=(mat(n,S,odd,a,b)+mat(n,S,odd,b,a))*W
    return (c.transpose()*solve(H,c))[0,0]
g0=gain(3,even,{0:1})
g1=gain(4,flip,{8:1})
print('Gram correction, no spectator',g0,'one spectator',g1)
print('J0 - J1',g1-g0)
assert g1-g0>0

# Proof roadmap. On each size fix coefficient 1 of the first X of the triple,
# and omit I. Use the stationary minimum on that affine space. Its Hessian is
# strictly positive locally by the simple PSD kernel and the pure-site formula.
# For an additive perturbation b the quadratic coefficient is
# f_b(W*) - (H'_a W*)^T H_a^{-1} (H'_a W*) on the tangent space.
# The linear term vanishes by parity. Only the displayed sectors contribute.
# H_{|0>v}(I tensor W) = diag(k,h) tensor H_v(W), also after differentiating v.
# Thus first-order corrections lift through every further pure spectator:
# their coefficient constraint vanishes by parity, so H solves the full system.
# Mixed terms from b's carrying different spectator flip masks vanish by Z.
# For |00>a + e(|10>+|01>)b, b=|000>, with z-z+=O(e^2), the minimum is
# h'(z+)(z-z+)+2J1 e^2+o(e^2), with h'(z+)>0 common by lifting W*. Solve for z(e) by IFT. Project onto either X outcome on one
# spectator. Ignore the common scale. The remaining perturbation has one
# unflipped b and one flipped b, hence the coefficient J0+J1. Each such slice
# is strictly positive by the certified difference. The other three Z slices
# stay strict by continuity from strict two-site inputs and pure-site lifting.
# To obtain all five nonzero slopes perturb on the simple determinant sheet:
# the unique local irreducible factor F has nonzero values on both product
# planes for each projector, hence cannot divide its own Euler derivative.
