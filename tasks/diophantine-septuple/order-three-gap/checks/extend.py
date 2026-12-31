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
    # At each step choose an unused place. Minimize the largest possible
    # number of child cosets. This order affects runtime only.
    from collections import Counter
    pending=systems[:]
    U=kernel.basis_matrix().transpose()
    schedule=[]
    while pending:
        choices=[]
        for p,rows,_,M,_ in pending:
            C=M*U
            Kc=C.left_kernel_matrix()
            size=max(Counter(tuple(Kc*vector(F,row)) for row in rows).values())
            choices.append((size,-C.rank(),p))
        prime=min(choices)[2]
        p,rows,_,M,_=next(t0 for t0 in pending if t0[0]==prime)
        pending=[t0 for t0 in pending if t0[0]!=p]
        C=M*U
        Kc=C.left_kernel_matrix()
        Ip,Jp=C.transpose().pivots(),C.pivots()
        W=U.matrix_from_columns(Jp)*C.matrix_from_rows_and_columns(Ip,Jp).inverse() if Jp else None
        schedule.append((p,rows,M,Kc,Ip,W))
        if Jp:U=U*C.right_kernel_matrix().transpose()
    assert U.ncols()==0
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
        subspaces=[y0]
        for p,rows,M,Kc,Ip,W in schedule:
            if not subspaces:break
            sign=vector(F,sum([symbol(x,p) for x in sv],[]))
            out=[]
            def key(x):return tuple(Kc*x)
            known={}
            for row in rows:
                val=vector(F,row)-sign
                known.setdefault(key(val),[]).append(val)
            for y in subspaces:
                z=M*y
                for val in known.get(key(z),[]):
                    w=y+W*vector(F,[val[i]-z[i] for i in Ip]) if W is not None else y
                    assert M*w==val
                    out.append(w)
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
    from curves import forms,primes
    from interval import pairs
    svs=sorted(set(svs))
    assert len(svs)==2,(i,j,svs)
    print('distinct class assignments',len(svs))
    def fixed(f):
        l=fs.index(f)
        return [v[l] for v in svs]
    z=t+1
    ones=[1,1]
    g=pairs[i,j]
    if i==8:
        assert sorted(fixed(t+1))==[-1,1]
        assert fixed(t+1)==fixed(t-1)
        small=[poly for poly in fs if poly.degree()==24]
        assert len(small)==1
        poly=small[0]
        assert fixed(poly)==[poly.leading_coefficient()]*2
        print("degree 24",list(poly))
        import sympy
        pp=list(sympy.primerange(3,10001))
        assert len(pp)==1228
        good=[p for p in pp if forced(ff,svs,p)]
        assert all(p in good for p in [3,5,7,11,13,17,19])
        print("forced",len(good),"digits",len(str(prod(good))),"exceptions",sorted(set(pp)-set(good)),flush=True)
    elif i==1:
        assert fixed(t+1)==fixed(t-1)==fixed(t+2)
        assert fixed(t*t+2*t-1)==ones
        print("growth, Section 9")
    elif i==3:
        name=11 if j>0 else -11
        assert fixed(T(forms[name]))==ones and forced(ff,svs,primes[name])
        print("degree 12",name,primes[name])
    elif i==0:
        assert fixed(z**8-4*z**6+6*z**4-8*z**3-12*z**2+8*z+8)==ones
        print("VIII")
    elif i in (4,5):
        if j>0:
            assert fixed(z**4-4*z*z+2)==ones
            print("E2")
        else:
            assert fixed(t+1)==fixed(t-1)
            for poly in [z**4-2*z*z-4*z-4,z**4-2*z*z+4*z+4]:assert fixed(poly)==ones
            print("V")
    elif i in (6,7):
        assert fixed(t+1)==fixed(t-1)
        if j>0:
            assert fixed(3*t**8+16*t**7+24*t**6-22*t**4-16*t**3-8*t**2-1)==[3,3]
        else:
            u=t**9+6*t**8+8*t**7-16*t**6-50*t**5-44*t**4-8*t**3+16*t**2-63*t-122
            poly=t**10+6*t**9+7*t**8-16*t**7-42*t**6-76*t**5-166*t**4-112*t**3+121*t**2+166*t+79
            assert fixed(poly)==ones and fixed(u)==fixed(t+1)
        print("growth, Section 6",j)
    else: raise ValueError((i,j))
def forced(ff,svs,p):
    squares={n*n%p for n in range(p)}
    allowed={(tuple(0 if b%p==0 else (1 if b%p in squares else -1) for b in d),e)
             for d in svs for e in [-1,1]}
    for a in range(p):
        choices=allowed
        for l,f in enumerate(ff):
            v=0
            for b in reversed(f):v=(v*a+b)%p
            if not v:continue
            s=1 if v in squares else -1
            choices=[(d,e) for d,e in choices if d[l]==0 or d[l]==(s if len(f)%2 else e*s)]
            if not choices:break
        if choices:return False
    return True
def test(i,j):
    J,fs,c=part(i,j)
    assert c in (1,2)
    assert sum(f.degree()for f in fs)%2==0
    audit(i,j,int(c),[list(map(int,f.list()))for f in fs])
def main():
    from interval import pairs
    for i,j in pairs:
        if i not in (2,9,10):test(i,j)
    print("PASS")
if __name__=="__main__":main()
