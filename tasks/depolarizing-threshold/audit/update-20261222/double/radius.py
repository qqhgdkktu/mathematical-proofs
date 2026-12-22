"""Uniform coercivity on the full six-site normal slice, using Arb.
The three-site root and the spectral formulas follow the paired-six audit.
"""
from state import root,orbits
import sys,time,numpy as np
from flint import arb as R, arb_mat as M, acb_mat as CM, acb as C, ctx
from itertools import product
if not __debug__:raise SystemExit("Assertions required")
clock=time.time()
def log(*a):print(*a,'sec',round(time.time()-clock,3),flush=True)
def matrix(A):return M(np.asarray(A).tolist())
def arr(A):return np.array(A.tolist(),dtype=object)
def eye(d):return matrix(np.eye(d,dtype=int))
def T(A):return A.transpose()
def kron(A,B):return matrix(np.kron(arr(A),arr(B)))
def col(A):return M(A.nrows()*A.ncols(),1,A.entries())
def cat(A):return matrix(np.hstack([arr(a) for a in A]))
def dot(A,B):return (T(A)*B)[0,0]
def norm(A):return dot(A,A).sqrt()
def prod(A,B):return A*B+B*A
def phi(A):
    Y=arr(A)
    for k in (1,2,4):
        J=np.arange(8)^k
        mask=((J[:,None]^J[None,:])&k)==0
        Y=Y*(1-2*h)+(Y+Y[J[:,None],J[None,:]])*mask*h
    return matrix(Y)
def audit(A):
    assert all(v.contains(0) for v in A.entries())
def spectral(rho):
    E=eye(8).tolist()
    e=[M(8,1,v) for v in E]
    P=[];lam=[]
    for i,j,k,l in [(0,3,5,6),(7,1,2,4)]:
        a,b,c,d=rho[i,i],rho[i,j],rho[j,j],rho[j,k]
        x,y=a,c+2*d
        delta=((x-y)**2+12*b*b).sqrt()
        for s in (-1,1):
            t=(x+y+s*delta)/2
            g=e[i]*(3*b)+(e[j]+e[k]+e[l])*(t-x)
            P.append(g/norm(g));lam.append(t)
        P.extend([(e[j]-e[k])/R(2).sqrt(),(e[j]+e[k]-2*e[l])/R(6).sqrt()])
        lam.extend([c-d,c-d])
    P=cat(P)
    audit(T(P)*P-eye(8));audit(T(P)*rho*P-matrix(np.diag(lam)))
    assert min(lam)>0
    return P,lam
def pd(A,bound,tag):
    n=A.nrows()
    x=np.array(A.tolist(),complex)
    assert np.max(abs(x-x.conj().T))<1.e-10
    print(tag,'smallest eigenvalue estimate',np.linalg.eigvalsh(x)[0],flush=True)
    x=x-np.eye(n)*float(bound)
    x=(x+x.conj().T)/2
    B=np.linalg.inv(np.linalg.cholesky(x))
    if type(A)==M:
        B=matrix(B.real)
        V=B*(A-bound*eye(n))*T(B)
    else:
        B=CM(B.tolist())
        V=B*(A-bound*CM(eye(n)))*T(B).conjugate()
    L=V.tolist()
    margin=min(L[i][i].real-sum(abs(v) for j,v in enumerate(row) if i!=j) for i,row in enumerate(L))
    log(tag,'certified margin after congruence',margin.str(7),'for bound',bound.str(7))
    assert margin>0
q,z,*w=root()
ctx.prec=144
h=2*q/3
e=[M(8,1,row) for row in eye(8).tolist()]
a=e[1]+e[2]+e[4]+e[7]*z
a=a/norm(a)
L=sum((matrix(orb)*x for orb,x in zip(orbits,w)),M(8,8))
b=2*phi(L)*a
L=L/norm(b); b=b/norm(b)
rho=phi(a*T(a))
audit(prod(rho,L)-phi(b*T(a)));audit(2*phi(L)*a-b)
P,lam=spectral(rho)
def sp(X):return T(P)*X*P
N=[e[i]-e[1]*(a[i,0]/a[1,0]) for i in [0,2,3,4,5,6,7]]
N=cat(N)
# Basis for a perpendicular cross a perpendicular.
Z=kron(N,N)
assert N.ncols()==7 and Z.ncols()==49
u=kron(a,a); V=cat([kron(b,a),kron(a,b)])
# Normal slice to the local unitaries, as in the five-use argument.
odd=[e[i]-e[1]*(a[i,0]/a[1,0]) for i in [2,4,7]]
even=e[3]+e[5]+e[6]
Nreal=cat(odd+[even+(2-z)*e[0]])
Nimag=cat([even-(2+z)*e[0]])
O=phi(prod(T(L),L))
B=phi(L)
D0=O-2*T(B)*B
def mapcols(F,X):
    return cat([col(sp(F(M(X.nrows(),1,[X[j,i] for j in range(X.nrows())])))) for i in range(X.ncols())])
def kf(t):
    return prod(phi(t*T(a)),L)-2*phi((B*t)*T(a))
def kb(t):
    return prod(phi(a*T(t)),L)-2*phi((B*a)*T(t))
def en(s):return phi(s*T(a))
def et(s):return phi(a*T(s))
H0=mapcols(en,eye(8))
T6=kron(H0,H0)
cols=[];positive=[];metrics=[]
for side in range(2):
    K=lambda x,y:kron(x,y) if side==0 else kron(y,x)
    # Coordinates on the shared normal component always in order A,B.
    for sign,local in [(1,Nreal),(-1,Nimag)]:
        def make(X,Y):
            return K(mapcols(kf,X),mapcols(en,Y))+sign*K(mapcols(kb,X),mapcols(et,Y))
        cols.append(cat([make(local,a),make(N,N)]))
        Z0=cat([K(local,a),Z])
        positive.append(T(Z0)*K(D0,eye(8))*Z0)
        metrics.append(T(Z0)*(3*K(O,eye(8))+R(3)/2*eye(64))*Z0)
G=cat([T6]+cols)
R0=eye(64)-V*T(V)-u*T(u)
log('Gram columns',G.nrows(),G.ncols())
r=R(3)/2500
s=R(9)/100000
kappa=R(13)/25000
assert G.nrows()==4096 and G.ncols()==270
def gram():
    rows=G.tolist()
    for row,(i,j,k,l) in zip(rows,product(range(8),repeat=4)):
        v=(1-r)*(lam[i]*lam[k]+lam[j]*lam[l])-s
        assert v>0
        iv=1/v
        for m,y in enumerate(row):row[m]=iv*y
    return T(G)*M(rows)
R6=arr(gram())
log('Gram formed')
H=eye(64)/2-R0*matrix(R6[:64,:64])*R0
pd(H,R('0.007'),'Schur on the 64 vectors')
Cross=R0*matrix(R6[:64,64:])
K=matrix(R6[64:,64:])+T(Cross)*H.inv()*Cross
J=arr(K)
# Real and imaginary directions. Factor i from the imaginary columns of G.
phase=[C(1)]*53+[C(0,1)]*50
phase=phase*2
E=np.full((206,206),C(0),dtype=object)
offset=0
for unused,M0 in enumerate(positive):
    n=M0.nrows()
    E[offset:offset+n,offset:offset+n]=arr(M0-kappa*metrics[unused])
    offset+=n
assert offset==206
for i in range(206):
    for j in range(206):
        eij=E[i,j]-phase[i].conjugate()*phase[j]*J[i,j]
        E[i,j]=C(eij.real) if i//103==j//103 else eij
# Only the two copies of the SAME 98 real coordinates may be exchanged.
idx=np.r_[4:53,54:103]
assert len(idx)==98
ijs=np.ix_(idx,103+idx)
A=E[ijs]
E[ijs]=(A+A.T)/2
E[np.ix_(103+idx,idx)]=E[ijs].conjugate().T
pd(CM(E.tolist()),R('0.000001'),'Schur on the 206 columns')
delta=R(1)/5000
c=R(77)/100
assert 2*(1-h)**6<c
d2=delta**2/(1-delta**2/2)**2
rem=s-c*d2*(1+1/r+1/kappa)
assert rem>R('0.000005')
print('radius',delta.str(9),'remaining HS coefficient',rem.str(10),flush=True)
log('PASS')
# Keep separate reserves for both operator and ray changes, then vary q.
from state import evalsys,poly
rawL=sum((matrix(orb)*x for orb,x in zip(orbits,w)),M(8,8))
slope=evalsys([q*2/3,z]+w[:-1],poly())[2]*R(2)/3/((3+z*z)*norm(2*phi(rawL)*a)**2)
assert dot(col(L),col(L))<R(8)/5
assert R('1.71')<slope and slope<R('1.72')
pd(R(4)*eye(8)/5-O,R('0.01'),'size of the local defect')
# ||D'_3(L)|| <= 36 ||L||^2_F, ||D''_3(L)|| <= 288 ||L||^2_F
err=(2*delta*36+delta**2*288/2)*R(8)/5
assert slope-err>R('1.68') and slope+err<R('1.75')
k0=R(485)/1000000
rx=(s-c*d2*(1+1/r+1/k0))/(1+d2)
rz=R(3)/2*(kappa-k0)/(1+d2)
assert rx>R('0.00000079') and rz>R('0.000052')
assert rx>(72+414720)*delta**2/40000 and rz>R(2)/40000
assert R('1.68')/2>R(4)/5
print('slope',slope.str(13),'drift less than',err.str(8),'reserves',rx.str(9),rz.str(9))
log('RATE CHECK PASS')
