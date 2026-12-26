"""Three nonzero computational amplitudes. An exact finite-block positivity test."""
from itertools import permutations,combinations_with_replacement
from collections import defaultdict
from flint import fmpz_mat,fmpz_poly
from math import comb,factorial
from fractions import Fraction as F
import sys,time
if not __debug__: raise RuntimeError("Enable assertions")

def types(n):
    for a in range(n//3+1):
        for b in range(max(a,1),(n-a)//2+1):
            yield a,b,n-a-b

def charges(a,b,c):
    # B,C are nonempty. Eliminate their first coordinates by the two differences.
    n=a+b+c
    masks=[(1<<a)-1,((1<<b)-1)<<a,((1<<c)-1)<<(a+b)]
    def bits(v):return [(v>>i)&1 for i in range(n)]
    def charge(x):
        return tuple(v+(x[a]+x[a+b] if i<a else -x[a] if i<a+b else -x[a+b]) for i,v in enumerate(x))
    def diff(x,y):return charge([i-j for i,j in zip(x,y)])
    rows=list(map(bits,range(1<<n)))
    t=defaultdict(list)
    for i,x in enumerate(rows): t[diff(x,rows[masks[0]])].append(i)
    for m in masks:assert m in t[(0,)*n]
    # One representative per permutation class of output charges.
    def key(q):
        return min(tuple((m&x).bit_count() for m in masks) for x in t[q])
    use={}
    for q in t:use.setdefault(key(q),q)
    ops={q:defaultdict(list) for q in use.values()}
    cells={}
    for q in ops:
        parts=defaultdict(int)
        for i in range(n):
            group=next(j for j,m in enumerate(masks) if (m>>i)&1)
            parts[group,tuple((v>>i)&1 for v in t[q])]|=1<<i
        cells[q]=tuple(parts.values())
    for i,x in enumerate(rows):
        for j,y in enumerate(rows):
            q=diff(x,y)
            if q not in ops or i==j==0:continue
            sig=tuple((u&m).bit_count() for m in cells[q] for u in (i,j,i&j))
            ops[q][sig].append((i,j))
    for q in ops: yield masks,t[q],list(ops[q].values())

def gram(n,words,targets,orbits,t):
    # Entries of 2*den(t) times the one-site channel.
    T,D=2*t.numerator,2*t.denominator
    K,H=(D+T)//2,(D-T)//2
    table=[[T**r*K**(n-r-s)*H**s for s in range(n+1-r)] for r in range(n+1)]
    def image(i,j,x):
        if (i^j)&(j^x):return 0
        return table[(i^j).bit_count()][(j^x).bit_count()]
    m=len(orbits);index={v:k for k,v in enumerate(targets)}
    A=[[[0]*m for _ in range(m)] for _ in range(6)]
    C=[[[0]*m for _ in targets] for _ in words]
    pairs=list(combinations_with_replacement(range(3),2))
    rho=defaultdict(list)
    for l,(i,j) in enumerate(pairs):
        for x,y in set([(words[i],words[j]),(words[j],words[i])]):
            for k in range(1<<n):
                v=image(x,y,k)
                if v: rho[x^y^k,k].append((l,v*D**n))
    for p,O in enumerate(orbits):
        for i,j in O:
            for a,x in enumerate(words):
                v=image(i,j,x)
                if v:C[a][index[i^j^x]][p]+=v
        for r in range(p,m):
            for i,j in O:
                for k,l in orbits[r]:
                    if i==k:
                        for a,v in rho.get((j,l),()):A[a][p][r]+=v
                    if j==l:
                        for a,v in rho.get((i,k),()):A[a][p][r]+=v
    for a,(i,j) in enumerate(pairs):
        for p in range(m):
            for r in range(p,m):
                A[a][p][r]-=2*sum(x[p]*y[r]+(x[r]*y[p] if i!=j else 0) for x,y in zip(C[i],C[j]))
                A[a][r][p]=A[a][p][r]
    return [fmpz_mat(g) for g in A],D**(2*n)

def form(A,u):
    x,y,z=u
    return A[0]*(x*x)+A[1]*(x*y)+A[2]*(x*z)+A[3]*(y*y)+A[4]*(y*z)+A[5]*(z*z)

def audit_sectors(a,b,c,amplitudes):
    import numpy as np
    for words,targets,orbits in charges(a,b,c):
        A,d=gram(a+b+c,words,targets,orbits,F(542,769))
        yield targets,orbits,np.array(form(A,amplitudes).tolist(),float)/float(d)

def newton(dets):
    # Monomial coefficients from values at (0,1,4,9,...), integers throughout
    h=list(dets)
    for k in range(1,len(h)):
        for i in range(len(h)-1,k-1,-1):
            h[i],r=divmod(h[i]-h[i-1],k*(2*i-k))
            assert r==0
    return h

def triangle(A):
    m=A[0].nrows()
    # Determinant at (1,x,y), of degree <= m in x^2,y^2 in total.
    z=[newton([form(A,[1,i,j]).det() for j in range(m-i+1)]) for i in range(m+1)]
    H=[newton([z[i][j] for i in range(m-j+1)]) for j in range(m+1)]
    # Newton products in the two coordinates.
    p=[fmpz_poly([1])]
    for i in range(m):p.append(p[-1]*fmpz_poly([-i*i,1]))
    C=fmpz_mat(m+1,m+1)
    for j in range(m+1):
        for i in range(m+1-j):C[i,j]=H[j][i]
    B=fmpz_mat([[p[j][i] for j in range(m+1)] for i in range(m+1)])
    D=B*C*B.transpose()
    terms={(m-i-j,i,j):D[i,j] for i in range(m+1) for j in range(m+1-i)}
    for x,y,z in [(0,1,3),(3,-2,1)]:
        assert sum(v*x**(2*i)*y**(2*j)*z**(2*k) for (i,j,k),v in terms.items())==form(A,(x,y,z)).det()
    return terms

def rearrange(terms,perm):
    # p[perm[0]]=x+y+z, p[perm[1]]=y+z, p[perm[2]]=z
    M=defaultdict(int)
    for deg,t in terms.items():
        i,j,k=map(deg.__getitem__,perm)
        for a in range(i+1):
            M[a,i+j-a,k]+=t*comb(i,a)
    R=defaultdict(int)
    for (a,j,k),v in M.items():
        for b in range(j+1):R[a,b,j+k-b]+=v*comb(j,b)
    return R
def critical():
    # The common-shift sector on three single excitations.
    w,v,o=list(charges(1,1,1))[2]
    m=len(o)
    assert w==[1,2,4] and v==[3,5,6] and m==15
    values=[]
    # Each determinant coefficient has degree at most 2*n*m=90 in t.
    for j in range(6*m+1):
        A,d=gram(3,w,v,o,F(j))
        assert d==64
        D=triangle(A)
        assert all(D[p]==x for pos,x in D.items() for p in permutations(pos))
        E=rearrange(D,(0,1,2))
        values.append(E)
    # Interpolate at j = 0,...,90 on a unit grid. Newton differences.
    def interp(key):
        a=[h[key] for h in values]
        p=fmpz_poly([1]);X=fmpz_poly([0,1]);D=fmpz_poly()
        for i in range(len(a)):
            q,r=divmod(a[0],factorial(i)); assert r==0
            D+=p*q
            a=[v-u for u,v in zip(a,a[1:])]
            p*=X-i
        return D
    polys={k:interp(k) for k in values[0]}
    assert len(polys)==136
    f=polys[0,0,m]
    X=fmpz_poly([0,1]);S=X**2
    P=320*S**5+776*S**4+752*S**3+195*S**2-234*S-81
    R=32*S**5-568*S**4+836*S**3+294*S**2-153*S-81
    assert f==31128880624384868352*P*R**2*(S-1)**11
    print('PASS factorization',P,flush=True)
    lo,hi,d=70481038,70588235,10**8
    def val(p,x,d):
        return sum(c*x**i*d**(p.degree()-i) for i,c in enumerate(p.coeffs()))
    assert val(f,lo,d)>0>val(f,hi,d)
    for it in range(72):
        mid=lo+hi
        lo*=2;hi*=2;d*=2
        if val(f,mid,d)>0:lo=mid
        else:hi=mid
    print('bracket for t: numerators, denominator',lo,hi,d)
    def sign(p):
        return sum(x*(lo**j if x>=0 else hi**j)*d**(p.degree()-j)
                   for j,x in enumerate(p.coeffs()))>0
    assert sign(-f.derivative())
    for k,p in polys.items():
        a,b,c=k
        if a+b<=1: assert p==f*(1 if a+b==0 else 5*(a+2*b))
        else: assert sign(p),k
    assert F(542,769)<F(lo,d)<F(hi,d)<F(12,17)
    assert val(P,lo,d)<0<val(P,hi,d)
    assert F(22138994956120,10**14)<F(3*(d-hi),4*d)<F(3*(d-lo),4*d)<F(22138994956121,10**14)
    print('PASS critical sector, 133 strictly positive coefficients, three vanish at the root')
    return lo,hi,d

def certify(n,subset=None):
    count=bad=total=mx=0
    start=time.monotonic()
    for parts in types(n):
        if subset is not None and parts!=subset: continue
        for words,v,orbits in charges(*parts):
            if parts==(1,1,1) and v==[3,5,6]:continue
            A,d=gram(n,words,v,orbits,F(12,17))
            D=triangle(A)
            k=sum(u<=0 for u in D.values())
            if k:
                for perm in permutations(range(3)):
                    M=rearrange(D,perm)
                    assert len(M)==len(D) and min(M.values())>0,(parts,v,k,perm)
                bad+=1
            total+=len(D);count+=1;mx=max(mx,len(orbits))
            print('PASS',parts,v,len(orbits),len(D),k,flush=True)
    if subset is None:
        assert count=={3:5,4:14,5:32,6:72,7:118,8:202}[n]
    print('SUMMARY n, sectors, max size, coefficients, sectors split, seconds:',n,count,mx,total,bad,round(time.monotonic()-start,2),flush=True)

if __name__=='__main__':
    args=list(map(int,sys.argv[1:] or [3,4,5,6,7,8]))
    assert args and all(3<=n<=8 for n in args)
    for n in args:
        if n==3:critical()
        certify(n)
