# Adapted from the supplement to Paper 309. Each candidate must belong to every local set.
"""Global squareclasses using affine spans of the local images; includes poles.
All variables and bounds are derived from exact sections and resultants.
"""
from growth import add,mul,k as ka,h as ha,a,r,s
from itertools import combinations
from sage.all import ZZ,QQ,PolynomialRing,GF,vector,matrix,EllipticCurve,prod
import sympy as sp
if not __debug__:raise RuntimeError('Enable assertions')
T=PolynomialRing(QQ,'t')
t=T.gen()
k,h=t*t-1,t*t+1
E=EllipticCurve(T.fraction_field(),[0,-h*(k-4)-k*(2-k),0,h*(k-4)*k*(2-k),0])
R,S=[E(k*h*(t+2*e)**2,k*h*(t+2*e)*(t*t+2*e*t-1)*(t+e)**2)for e in [-1,1]]
F=GF(2)
def part(i,j):
    x,y=add(mul(i,r),mul(j,s))
    b=x/(ka*ha)
    J=ka*(b-1)*(b-(a-2)**2)*(b-(a+2)**2)
    fac=J.factor()
    fs=[f*ZZ(f.denominator()) for f,e in fac if e%2]
    c=ZZ((QQ(fac.unit())*prod(f.denominator()for f,e in fac if e%2)).squarefree_part())
    H=J/(c*prod(fs)); assert H.numerator().is_square() and H.denominator().is_square(),(c,H.factor())
    return J,fs,c

def symbol(z,p):
    z=int(z)
    assert z
    e=0
    while z%p==0:e^=1;z//=p
    if p==2:return [e,int(z%4==3),int(z%8 in (3,5))]
    return [e,int(pow(z,(p-1)//2,p)!=1)]
def local_classes(ff,c,p):
    # At higher odd primes use precision 1 for unambiguous residue classes
    # and lift only those with several zeros.
    order=3 if p==2 else 1
    null=[0]*(order if p==2 else 2)
    scale=vector(F,sum([([0,1,0] if p==2 else [0,1]) if len(f)%2==0 else null for f in ff],[]))
    shifts=[0*scale,scale]
    if p==2:shifts.extend([vector(F,sum([([0,i,1] if len(f)%2==0 else null)for f in ff],[]))for i in [0,1]])
    out=set()
    from math import comb
    def unresolved(poly,x,n,value):
        if not value:return True
        if n>=order and value%p**(n-order+1):return False
        goal=order
        while value%p==0:
            goal+=1
            value//=p
        for j in range(1,min(len(poly),(goal-1)//n+1)):
            q=p**(goal-j*n)
            c=sum(comb(i,j)*poly[i]*pow(x,i-j,q)for i in range(j,len(poly)))
            if c%q:return True
        return False
    def visit(a,b,n,rev):
        x=b if rev else a
        coefs=[f[::-1] for f in ff] if rev else ff
        values=[]
        for f in coefs:
            t=0
            for z in reversed(f):t=t*x+z
            values.append(t)
        missing=[l for l,v in enumerate(values) if unresolved(coefs[l],x,n,v)]
        if len(missing)>1 or (p<=3 and n<order+1):
            assert n<80
            for z in range(p):
                if rev:visit(1,b+z*p**n,n+1,True)
                else:visit(a+z*p**n,1,n+1,False)
            return
        if missing:
            values[missing[0]]=1
            values[missing[0]]=c*prod(values)
        elif any(symbol(c*prod(values),p)):return
        v=vector(F,sum([symbol(x,p) for x in values],[]))
        for sh in shifts:out.add(tuple(v+sh))
    for n in range(p):visit(n,1,1,False)
    visit(1,0,1,True)
    return out

def audit(i,j,c,ff):
    fs=list(map(T,ff))
    x=(i*R+j*S)[0]
    b=x/(k*h)
    J=k*(b-1)*(b-(t-2)**2)*(b-(t+2)**2)
    assert (J/(c*prod(fs))).is_square()
    assert len(set(fs))==len(fs) and all(f.leading_coefficient()>0 for f in fs)
    assert all(f.is_irreducible() and ZZ(1)==__import__('math').gcd(*map(int,f.list())) for f in fs)
    n=len(fs)
    V={(l,2)for l in range(n)}
    for l in range(n):V.update((l,int(p)) for p in ZZ(c).prime_divisors())
    for l,m in combinations(range(n),2):
        for p in ZZ(fs[l].resultant(fs[m])).prime_divisors():
            V.update([(l,int(p)),(m,int(p))])
    V=sorted(V)

    # Isolate every real root on the two open intervals using exact arithmetic.
    X=sp.Symbol('X')
    events=[]
    for l,f in enumerate(ff):
        g=sp.Poly.from_list(f[::-1],X,domain=sp.ZZ)
        for (u,v),e in g.intervals(eps=sp.Rational(1,10000)):
            assert e==1
            assert v < -3 or u>3 or (-3<u<=v<3)
            if v < -3 or u>3:events.append((u,v,l))
    events.sort()
    assert all(z[1]<w[0] for z,w in zip(events,events[1:]))
    signs=[]
    for side in [1,-1]:
        sv=[side**int(f.degree())for f in fs]
        for u,v,l in events[::-side]:
            if side*u>0:
                if prod(sv)>0:signs.append(sv[:])
                sv[l]*=-1
        if prod(sv)>0:signs.append(sv)
    systems=[]
    for p in [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]:
        rows=local_classes(ff,c,p)
        assert rows
        base=vector(F,next(iter(rows)))
        K=matrix(F,[vector(F,y)-base for y in rows]).right_kernel_matrix()
        M=matrix(F,[sum([symbol(q,p) if l==m else symbol(1,p)for m in range(n)],[])for l,q in V]).transpose()
        systems.append((p,rows,K,M,base))
    ps=sorted({q for l,q in V})
    parity=[[int(q==p) for l,q in V]for p in ps]
    left=matrix(F,parity+[row for p,rows,K,M,base in systems for row in K*M])
    # Retain every consistent sign choice. No need to enumerate kernel vectors
    # if the projected squareclasses on the selected factors are constant.
    kernel=left.right_kernel()
    print(i,j,'c',c,'variables',len(V),'nullity',kernel.dimension(),'real choices',len(signs),flush=True)
    svs=[]
    piv=left.transpose().pivots()
    base_matrix=left.matrix_from_rows(piv)
    consistent=0
    for sv in signs:
        target=[int(c%p==0)for p in ps]
        for p,rows,K,M,base in systems:
            v=vector(F,sum([symbol(s,p)for s in sv],[]))
            target.extend(K*(base-v))
        target=vector(F,target)
        y0=base_matrix.solve_right(vector(F,[target[j]for j in piv]))
        if left*y0!=target:continue
        consistent+=1
        # Branch on the full images at successive primes instead of enumerating all free bits.
        U=kernel.basis_matrix().transpose()
        subspaces=[y0]
        for p,rows,_,M,_ in systems:
            if not subspaces:break
            sign=vector(F,sum([symbol(x,p) for x in sv],[]))
            C=M*U
            part=C.transpose().pivots()
            possible=set(rows)
            out=[]
            if not part:
                out=[y for y in subspaces if tuple(M*y+sign) in possible]
            else:
                V0=C.pivots()
                inv=C.matrix_from_rows_and_columns(part,V0).inverse()
                lift=U.matrix_from_columns(V0)*inv
                proj=M*lift
                candidates=[vector(F,row)-sign for row in rows]
                for y in subspaces:
                    z=M*y
                    for row in candidates:
                        rhs=row-z
                        v=vector(F,[rhs[i]for i in part])
                        if proj*v==rhs:out.append(y+lift*v)
                U=U*C.right_kernel_matrix().transpose()
            subspaces=out
            if len(subspaces)>20000:raise ValueError("too many cosets")
        if subspaces:
            assert U.ncols()==0
            for y in subspaces:
                d=sv[:]
                for w,(l,q) in zip(y,V):
                    if w:d[l]*=q
                svs.append(tuple(d))
    print("consistent signs",consistent,"affine candidates",consistent*2**kernel.dimension(),"surviving",len(svs))
    z=t+1
    def fixed(f):
        l=fs.index(f)

        print(f,[d[l]for d in svs],flush=True)
        return [d[l]for d in svs]
    ones=[1]*len(svs)
    if (i,j) in OCT:
        assert fixed(z**8-4*z**6+6*z**4-8*z**3-12*z**2+8*z+8)==ones
    elif (i,j) in QUART:
        assert fixed(z**4-4*z*z+2)==ones
    elif (i,j) in NEG:
        assert fixed(t+1)==fixed(t-1)
        for f in [z**4-2*z*z-4*z-4,z**4-2*z*z+4*z+4]:assert fixed(f)==ones
    elif (i,j) in FRONT:
        assert fixed(t+1)==fixed(t-1)
        small=[f for f in fs if f.degree()==16]
        assert len(small)==3 and all(fixed(f)==ones for f in small)
        # d_l f_l(X,Y) square implies a common sign for odd-degree
        # unit evaluations at X/Y when Y is a p-adic unit.
        import sympy
        primes=list(sympy.primerange(3,10001))
        assert len(primes)==1228
        forced=[]
        for p in primes:
            squares={n*n%p for n in range(p)}
            # Each class tuple can be reduced coefficient by coefficient.
            tests=[([v%p for v in reversed(f)],len(f)%2==0) for f in ff]
            allowed=set(tuple(0 if b%p==0 else (1 if b%p in squares else -1) for b in d) for d in svs)
            def possible(x):
                # Common sign +1 or -1. Zero entries impose no restriction.
                choices=[(d,e) for d in allowed for e in [1,-1]]
                for l,(f,odd) in enumerate(tests):
                    v=0
                    for z0 in f:v=(v*x+z0)%p
                    if not v:continue
                    a=1 if v in squares else -1
                    choices=[(d,e) for d,e in choices if d[l]==0 or d[l]==(a*e if odd else a)]
                    if not choices:return False
                return True
            if not any(possible(x) for x in range(p)):forced.append(p)
        digits=len(str(prod(forced)))
        assert len(forced)>900
        print("Forced primes",len(forced),"digits",digits,"exceptions",sorted(set(primes)-set(forced)),flush=True)
    elif (i,j) in TEN:
        assert fixed(t+1)==fixed(t-1)==fixed(t+2)
        assert fixed(t**2+2*t-1)==ones
    elif (i,j) in NEXT:
        assert fixed(t+1)==fixed(t-1)
        if j>0:assert fixed(3*t**8+16*t**7+24*t**6-22*t**4-16*t**3-8*t**2-1)==[3]*len(svs)
        else:
            g=t**9+6*t**8+8*t**7-16*t**6-50*t**5-44*t**4-8*t**3+16*t**2-63*t-122
            H=t**10+6*t**9+7*t**8-16*t**7-42*t**6-76*t**5-166*t**4-112*t**3+121*t**2+166*t+79
            assert fixed(H)==ones
            assert fixed(g)==fixed(t+1)
            assert not any(all(f(n)%3!=2 for f in [H,g*(t+1),t**2-1]) for n in range(3))
    else: raise ValueError((i,j))
    assert len(svs)==(3 if (i,j)==(1,-10) else 2)
def test(i,j):
    J,fs,c=part(i,j)
    assert c in (1,2)
    assert sum(f.degree()for f in fs)%2==0
    audit(i,j,int(c),[list(map(int,f.list()))for f in fs])
TEN=[(1,10),(1,-10)]
OCT=[(0,9)]
FRONT=[(6,9),(6,-9)]
NEG=[(3,-10),(3,-8),(2,-9),(4,-9)]
QUART=[(3,10),(3,8),(2,9),(4,9)]
NEXT=[(4,7),(4,-7),(5,8),(5,-8)]
if __name__=='__main__':
    for i,j in FRONT+NEXT+NEG+QUART+OCT+TEN:test(i,j)
    print("PASS")
