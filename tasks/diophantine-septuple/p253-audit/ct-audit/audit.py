"""Independent, standard-library audit of the 23 positive CT certificates in Paper 253 v1.

Usage: python3 audit.py /path/to/unpacked/supplement
See AUDIT.md for the mathematical argument. No code is imported from the supplement.
"""
import json
import sys
import tarfile
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required. Run without -O and without PYTHONOPTIMIZE.")

LABELS = ['T1', 'T2', 'T3', 'T4', 'D0', 'eps_1', 'eps_2']
I = range(4)
J = range(6)
WEDGE = [(0,1),(0,2),(1,2),(0,3),(3,1),(2,3)]

def square(q):
    return q >= 0 and isqrt(q.numerator)**2 == q.numerator and isqrt(q.denominator)**2 == q.denominator

def prime(p):
    return p >= 2 and all(p % k for k in range(2, isqrt(p)+1))

def factors(n, primes):
    # Return bits for -1 and the listed primes. Fail on any unlisted factor.
    assert n
    bits = int(n < 0)
    n = abs(n.numerator) * n.denominator
    for i, p in enumerate(primes,1):
        while n % p == 0:
            n //= p
            bits ^= 1 << i
    assert n == 1, ('unlisted factor', n)
    return bits

def rank(vectors):
    basis = {}
    for v in vectors:
        while v:
            k = v.bit_length()
            if k not in basis:
                basis[k] = v
                break
            v ^= basis[k]
    return len(basis)

def val_unit(q,p):
    assert q and p
    u, d = q.numerator, q.denominator
    v = 0
    while u % p == 0:
        u //= p
        v += 1
    while d % p == 0:
        d //= p
        v -= 1
    m = 8 if p == 2 else p
    return v, (u * pow(d,-1,m)) % m

def vp(q,p):
    return val_unit(q,p)[0] if q else float('inf')

def local_class(q,p):
    assert q
    if not p:
        return int(q < 0)
    v,u = val_unit(q,p)
    if p == 2:
        # The odd unit mod 8 maps multiplicatively to the XOR group on bits 1 and 2.
        return (u-1) | (v&1)
    return (v&1) | (2 if pow(u,(p-1)//2,p) != 1 else 0)

def hilbert_bit(a,b,p):
    # a,b are the local_class outputs.
    if not p:
        return a & b
    if p == 2:
        x,y = (a & 6)+1, (b & 6)+1
        return (((x-1)//2)*((y-1)//2) + a*((y*y-1)//8) + b*((x*x-1)//8)) & 1
    return (a*b*((p-1)//2) + (a>>1)*b + (b>>1)*a) & 1

def kummer_image(w, roots):
    x = [w-r for r in roots]
    if 0 in x:
        x[x.index(0)] = prod(a for a in x if a)
    return x

def verify_basis(c, w, p0):
    """Check all witness abscissae and obtain dim Sel2 as an intersection dimension."""
    data = c['selmer']
    S = data['support']
    assert sorted(set(S)) == S and 2 in S and all(map(prime,S))
    for a,b in combinations(w,2):
        factors(a-b,S)
    basis = data['basis']
    assert [row['label'] for row in basis] == LABELS
    A = [list(map(Q,row['coords'])) for row in basis]
    B = [list(map(Q,row['characters'])) for row in basis]
    for i,a in enumerate(A):
        assert len(a) == 5 and all(a) and square(prod(a))
        if i < 5:
            image = kummer_image(w[i] if i<4 else p0, w)
            assert all(square(s*t) for s,t in zip(a,image))
        assert len(B[i]) == 4 and all(B[i])
        assert all(square(B[i][j]*prod(a[k] for k in I if k!=j)) for j in I)
    d = len(S)+1
    assert rank(sum(factors(a[j],S) << (j*d) for j in I) for a in A) == len(LABELS)
    local_rows = []
    globals_ = [0]*(4*d)
    candidate = [0]*len(LABELS)
    offset = 0
    for p in [0]+S:
        b = 1 if not p else 3 if p==2 else 2
        def encode(a):
            return sum(local_class(a[j],p) << (offset+j*b) for j in I)
        points = []
        for witness in data['local_witnesses']:
            if witness['place'] == p:
                if witness['kind']=='unramified2':
                    # Q2(z), z^2+z+1=0. x=4z yields the conjugate degree-two divisor.
                    assert p==2 and witness['w']=='0,4'
                    u,v=1,0
                    for r in w:
                        u,v=-r*u-4*v,4*u-(4+r)*v
                    assert (u,v)!=(0,0)
                    while not (u%4 or v%4):
                        u,v=u//4,v//4
                    assert any((i%2 or j%2) and (i*i-j*j-u)%8==0 and
                               (2*i*j-j*j-v)%8==0 for i,j in product(range(8),repeat=2))
                    coords=[r*r+4*r+16 for r in w]
                else:
                    z = Q(witness['w'])
                    coords = kummer_image(z,w)
                assert local_class(prod(coords),p)==0
                points.append(encode(coords))
        assert rank(points)==2*b
        local_rows.extend(points)
        for i,t in enumerate([-1]+S):
            for j in I:
                globals_[4*i+j] |= local_class(t,p) << (offset+j*b)
        for i,a in enumerate(A):
            candidate[i] |= encode(a)
        offset += 4*b
    assert rank(globals_)==4*d
    assert rank(local_rows + candidate)==rank(local_rows)
    dimsel = rank(local_rows)+4*d-rank(local_rows+globals_)
    assert dimsel == data['dim'] == len(LABELS)
    return A,B

def torsion(c,w):
    """Count F_p and F_(p^2) points directly via the quadratic norm."""
    orders = []
    for row in c['torsion']['good_prime_orders']:
        p = row['p']
        assert prime(p) and p>2 and len({x%p for x in w}) == 5
        squares = {x*x % p for x in range(p)}
        d = next(k for k in range(2,p) if k not in squares)
        chi = [0] + [1 if k in squares else -1 for k in range(1,p)]
        n1 = p+1 + sum(chi[prod(u-r for r in w)%p] for u in range(p))
        r0 = [r%p for r in w]
        n2 = p*p+1 + sum(chi[prod((u-r)**2 - d*v*v for r in r0)%p]
                          for u,v in product(range(p),repeat=2))
        n = (n1*n1+n2)//2-p
        assert (n1,n2,n) == (row['C_Fp'],row['C_Fp2'],row['J_Fp'])
        orders.append((p,n))
    assert any(p!=q and gcd(x,y)==16 and x%q and y%p for (p,x),(q,y) in combinations(orders,2))

def kernel(matrix):
    # Exact null vector of a rank-five matrix.
    A=[list(map(Q,r)) for r in matrix]
    pivots=[]
    for j in J:
        i=len(pivots)
        r=next((k for k in range(i,6) if A[k][j]),None)
        if r is None:
            continue
        A[i],A[r]=A[r],A[i]
        A[i]=[x/A[i][j] for x in A[i]]
        for k in J:
            if k!=i:
                A[k]=[x-A[k][j]*y for x,y in zip(A[k],A[i])]
        pivots.append(j)
    assert len(pivots)==5
    k=next(j for j in J if j not in pivots)
    v=[0]*6
    v[k]=1
    for i,j in enumerate(pivots):
        v[j]=-A[i][k]
    assert all(not sum(a*b for a,b in zip(row,v)) for row in matrix)
    return v

def recover(model, roots, expected):
    # Fisher--Yan (32). G is antidiagonal; H is the Hessian divided by lambda.
    coeff=model['coefficients']
    assert len(coeff)==21
    H=[[0]*6 for i in J]
    lam=int(model['lambda'])
    assert lam>0
    for (i,j),q in zip(combinations_with_replacement(J,2),coeff):
        H[i][j]=H[j][i]=int(q)*(2 if i==j else 1)
    xi=[]
    vectors=[]
    for r in roots:
        v=kernel([[r*lam*(i+j==5)-H[i][j] for j in J] for i in J])
        vectors.append(v)
        pf=sum(v[i]*v[5-i] for i in range(3))
        assert pf
        xi.append(pf/prod(r-s for s in roots if r!=s))
    assert len(expected)==5 and all(square(xi[i]*xi[5]*expected[i]) for i in range(5))
    return H,lam,vectors

def check_translation(aux,kernels,index):
    # A_i^* A_6 is the translation matrix up to a common scalar.
    def skew(u):
        A=[[0]*4 for _ in I]
        for (i,j),v in zip(WEDGE,u):
            A[i][j],A[j][i]=v,-v
        return A
    M=[list(map(Q,row)) for row in aux['translation_matrix']]
    assert aux['translation_orientation']=='Mt'
    X,Y=skew(kernels[index]),skew(kernels[5])
    XM=[[sum(X[i][k]*M[k][j] for k in I) for j in I] for i in I]
    u,v=next((XM[i][j],Y[i][j]) for i,j in product(I,repeat=2) if Y[i][j])
    assert u and all(XM[i][j]*v==Y[i][j]*u for i,j in product(I,repeat=2))

def check_aux_point(H,lam,lead,point,kernels,index):
    a,b,c,d=map(Q,point)
    L=[[0,0,d,0,c,b],[0,-d,0,c,0,-a],[d,0,0,-b,-a,0],[-c,b,-a,0,0,0]]
    B=[[sum(x[i]*H[i][j]*y[j] for i,j in product(J,repeat=2))/lam
        for y in L] for x in L]
    def det(i,j,k,l):
        return B[i][k]*B[j][l]-B[i][l]*B[j][k]
    for i,j,k in combinations(I,3):
        for u,v,w in combinations(I,3):
            assert B[i][u]*det(j,k,v,w)-B[i][v]*det(j,k,u,w)+B[i][w]*det(j,k,u,v)==0
    N=[[-lead*det(i,j,k,l) for k,l in WEDGE] for i,j in WEDGE]
    q=next((k for k in J if N[k][k]),None)
    assert q is not None and square(N[q][q])
    # Each eigencomponent vanishes exactly at the corresponding zero of Xi.
    z=N[q]
    vanished=[i for i in J if not sum(z[j]*kernels[i][5-j] for j in J)]
    assert vanished==[index,5]

# Sparse polynomials in four variables.
def read_poly(terms,degree,integers=False):
    poly={tuple(m):Q(a) for m,a in terms}
    assert len(poly)==len(terms)
    assert all(len(m)==4 and min(m)>=0 and sum(m)==degree and a for m,a in poly.items())
    if integers:
        assert all(v.denominator==1 for v in poly.values())
        return {k:int(v) for k,v in poly.items()}
    return poly

def linear(pairs):
    ans=defaultdict(int)
    for c,P in pairs:
        if c:
            for m,a in P.items():
                ans[m]+=a*c
    return {m:a for m,a in ans.items() if a}

def mul(P,R):
    ans=defaultdict(int)
    for (i,j,k,l),x in P.items():
        for (u,v,w,t),y in R.items():
            ans[i+u,j+v,k+w,l+t]+=x*y
    return {m:a for m,a in ans.items() if a}

def minor(B,i,j,k,l):
    return linear([(1,mul(B[i][k],B[j][l])),(-1,mul(B[i][l],B[j][k]))])

def kummer(H,lam,lead,blk,primes):
    # Fisher--Yan (17), Section 2.6. Work integrally until the final division.
    x=[{tuple(int(i==j) for j in I):1} for i in I]
    L=[[0,0,4,0,3,2],[0,-4,0,3,0,-1],[4,0,0,-2,-1,0],[-3,2,-1,0,0,0]]
    def entry(a,b):
        return linear((H[i][j]*(1 if a[i]*b[j]>0 else -1),
                       mul(x[abs(a[i])-1],x[abs(b[j])-1]))
                      for i,j in product(J,repeat=2) if a[i]*b[j])
    B=[[entry(a,b) for b in L] for a in L]
    F=read_poly(blk['kummer_terms'],4,True)
    assert gcd(*F.values())==1
    scale=Q(blk['kummer_fk_scale'])
    factors(scale,primes)
    det=linear((1,mul(B[0][i],minor(B,1,2,(i+1)%3,(i+2)%3))) for i in range(3))
    assert det==mul(mul(x[3],x[3]),linear([(scale*lam**3,F)]))
    N=[read_poly(t,4) for t in blk['odd_product_terms']]
    assert len(N)==36
    for (i,j),(k,l),P in zip((a for a in WEDGE for _ in WEDGE),WEDGE*6,N):
        assert linear([(lam**2,P)]) == linear([(-lead,minor(B,i,j,k,l))])
    return F,N

def mons(d):
    return [(i,j,d-i-j) for i in range(d+1) for j in range(d+1-i)]

def proper_intersection(E,q,F):
    # E,q,F on x_0=0 span all degree-six forms after multiplying by monomials.
    p=1000000007
    piv={}
    for poly,d in [(E,2),(q,2),(F,4)]:
        pp={e[1:]:v%p for e,v in poly.items() if e[0]==0}
        for a,b,c in mons(6-d):
            col=[pp.get((i-a,j-b,k-c),0) for i,j,k in mons(6)]
            while any(col):
                idx=next(i for i,v in enumerate(col) if v)
                if idx not in piv:
                    inv=pow(col[idx],-1,p)
                    piv[idx]=[(v*inv)%p for v in col]
                    break
                col=[(v-col[idx]*u)%p for v,u in zip(col,piv[idx])]
    assert len(piv)==28, 'no certificate of proper intersection'

def functions(blk,F,N,eps,primes):
    # Independence makes the norm squareclasses a complete test of divisor labels.
    for n in range(1,16):
        assert not square(prod(eps[i] for i in I if n>>i&1))
    funcs={}
    for fn in blk['functions']:
        i,h=fn['torsion_index'],fn['hyperplane']
        assert i in I and h in I and (i,h) not in funcs
        E=read_poly(fn['even_terms'],2,True)
        v=list(map(int,fn['odd_coefficients']))
        assert len(v)==6
        q=read_poly(fn['primitive_norm_quadratic_terms'],2,True)
        assert gcd(*q.values())==1
        k,t=Q(fn['norm_scalar']),Q(fn['kummer_multiple'])
        factors(k,primes)
        factors(t.denominator,primes)
        assert k and square(k*eps[i]), 'wrong divisor label'
        assert mul(E,E)==linear([(v[a]*v[b],N[6*a+b]) for a,b in product(J,repeat=2)]
                                +[(k,mul(q,q)),(t,F)])
        proper_intersection(E,q,F)
        funcs[i,h]=(E,v,q,k)
    assert len(funcs)==16
    return funcs

def prep(row,c,blk,*,five=None,left=5):
    curve=c['curve']
    X=list(map(Q,row['entries']))
    roots=[-1/a for a in X]
    assert len(set(roots))==6 and sorted(X)==sorted(map(Q,curve['sextuple']))
    X=list(map(Q,curve['sextuple']))
    roots=[-1/a for a in X]
    if five is None:
        assert all(square(1+x*y) for x,y in combinations(X,2))
    else:
        # x=e/(1+e); sixth factor corresponds to the old infinity.
        assert X==[t+1 for t in five]+[Q(1)]
        assert prod(row_ for row_ in five)!=0
    assert roots==list(map(Q,curve['roots_e']))
    sextic=list(map(int,curve['integral_sextic']))
    assert len(sextic)==7 and square(sextic[0]) and sextic[-1]==prod(X)*sextic[0]!=0
    assert all(sum(a*r**i for i,a in enumerate(sextic))==0 for r in roots)
    w=curve['quintic_roots']
    a,d=Q(curve['quintic_scale']),Q(curve['quintic_offset'])
    assert w==[d+a/(r-roots[-1]) for r in roots[:-1]] and len(set(w))==5
    p0=d-a/roots[-1]
    assert p0==Q(curve['P0_W']) and p0 not in w and square(prod(p0-r for r in w))
    A,B=verify_basis(c,w,p0)
    torsion(c,w)
    assert blk['left_label']==LABELS[left] and list(map(Q,blk['left_class']))==A[left]
    S=blk['support']
    assert sorted(set(S))==S and set(S)<=set(c['pairing']['support']) and (five is not None or S==c['pairing']['support']) and all(map(prime,S))
    factors(2*sextic[-1],S)
    for r in roots:
        factors(r.denominator,S)
    for r,s in combinations(roots,2):
        factors(r-s,S)
    for b in B:
        for t in b:
            factors(t,S)
    H,lam,_=recover(blk['epsilon_model'],roots,A[left])
    factors(lam,S)
    for i,aux in enumerate(blk['aux_models']):
        assert aux['torsion_index']==i
        if c['schema']=='ctpairing/1':
            continue
        for tag,expected in [('torsion',A[i]),('sum',[x*y for x,y in zip(A[i],A[left])])]:
            aux_H,aux_lam,kernels=recover(
                {'coefficients':aux[tag+'_coefficients'],'lambda':aux[tag+'_lambda']},roots,expected)
            if tag=='torsion':
                check_aux_point(aux_H,aux_lam,sextic[-1],aux['auxiliary_point'],kernels,i)
            else:
                check_translation(aux,kernels,i)
    assert len(blk['aux_models'])==4
    F,N=kummer(H,lam,sextic[-1],blk,S)
    funcs=functions(blk,F,N,A[left],S)
    return F,N,funcs,B

def cases(sup):
    rows=json.loads((sup/'rows.json').read_text())['rows']
    assert len(set(r['id'] for r in rows))==len(rows)==23
    with tarfile.open(sup/'evidence/certificates.tar.xz','r:xz') as t:
        saved={name:t.extractfile(name).read() for name in t.getnames()}
    assert len(saved)==46
    for row in rows:
        name=row['id']+'_cert'
        c=json.loads(saved[name+'.json'])
        raw=saved[name+'_data.json']
        assert sha256(raw).hexdigest()==c['certificate']['companion_sha256']
        comp=json.loads(raw)
        assert len(comp['left_blocks'])==1
        yield row,c,comp['left_blocks'][0]

def extras(sup,folder):
    rawrows=json.loads((sup/'selection_ledger.json').read_text())['selected_rows']
    for name in ['S4106','S3389']:
        row,=[r for r in rawrows if r['id']==name]
        c=json.loads((folder/(name+'-retry.json')).read_text())
        data=(folder/(name+'-retry_data.json')).read_bytes()
        assert c['certificate']['companion_sha256']==sha256(data).hexdigest()
        blk,=json.loads(data)['left_blocks']
        yield row,c,blk

def eval_poly(P,x):
    return sum(a*x[0]**i*x[1]**j*x[2]**k*x[3]**l for (i,j,k,l),a in P.items())

def partial(P,x,k):
    return sum(a*m[k]*prod(v**(n-(i==k)) for i,(v,n) in enumerate(zip(x,m)))
               for m,a in P.items() if m[k])

def signs_products(classes,p,characters):
    return {label:(-1)**(sum(hilbert_bit(a,local_class(b,p),p)
                             for a,b in zip(classes,row))%2)
            for label,row in zip(LABELS,characters)}

def p_root(x,p):
    # Rebuild a root without reading the saved odd_root_approximation.
    a=vp(x,p)
    assert a%2==0
    unit=x/Q(p)**a
    mod=p**100
    n=(unit.numerator*pow(unit.denominator,-1,mod))%mod
    if p==2:
        assert n%8==1
        r=1
        for i in range(3,100):
            if (r*r-n)%(2**(i+1)):
                r+=2**(i-1)
    else:
        r=next(i for i in range(1,p) if (i*i-n)%p==0)
        for _ in range(7):
            r=(r-(r*r-n)*pow(2*r,-1,mod))%mod
    assert (r*r-n)%mod==0
    return r*Q(p)**(a//2)

def finite(row,F,N,funcs,characters):
    p=row['p']
    z=list(map(Q,row['coordinates']))
    assert len(z)==4 and all(vp(x,p)>=0 for x in z)
    hvar=row['hensel_variable']
    assert hvar in I and any(z[j]==1 and j!=hvar for j in I)
    dv=vp(partial(F,z,hvar),p)
    fv=vp(eval_poly(F,z),p)
    assert fv>2*dv
    delta=fv-dv
    # In a common integral chart, each t_i=N_i,pivot varies by O(p^eta).
    k=row['odd_pivot']
    assert k in J
    column=[N[6*i+k] for i in J]
    t=[eval_poly(P,z) for P in column]
    eta=delta+min(vp(a,p) for P in column for a in P.values())
    r=p_root(t[k],p)
    v=vp(r,p)
    v2=int(p==2)
    err=min(vp(r*r-t[k],p),eta)
    assert err>2*(v+v2)
    dr=err-v-v2
    assert dr>v+2*v2
    # Class of E +/- W/r from (r E +/- W)/r, where W = v^T N_{*,pivot}.
    summary=[]
    margin=float('inf')
    for h in I:
        fsign=[[],[]]
        for i in I:
            E,vec,q,scalar=funcs[i,h]
            e=eval_poly(E,z)
            W=sum(a*b for a,b in zip(vec,t))
            err_num=min(v+delta,vp(e,p)+dr,eta)
            for j,s in enumerate((1,-1)):
                numerator=r*e+s*W
                m=err_num-vp(numerator,p)-2*v2
                assert m>0 and numerator
                margin=min(margin,m,dr-v-2*v2)
                fsign[j].append(local_class(numerator/r,p))
            assert fsign[0][-1]^fsign[1][-1]==local_class(scalar,p)
        pos,neg=[signs_products(classes,p,characters) for classes in fsign]
        assert pos==neg==row['hyperplane_products'][h]
        summary.append(pos)
    return summary,margin

def univar(P,x):
    # Restrict to (x0,x1,x2,t).
    c=[0]*5
    for (a,b,d,e),u in P.items():
        c[e]+=x[0]**a*x[1]**b*x[2]**d*u
    return c

def horner(c,t):
    v=0
    for a in reversed(c):
        v=v*t+a
    return v

def signed_interval(c,lo,hi):
    l=u=0
    for a in reversed(c):
        vals=l*lo,l*hi,u*lo,u*hi
        l,u=min(vals)+a,max(vals)+a
    return 1 if l>0 else -1 if u<0 else 0

def real_line(F,N):
    # Search on simple rational lines, independent of all archived witness boxes.
    from itertools import chain
    simple=[0,1,-1,2,-2,3,-3,4,-4]
    lines=chain(((1,a,b) for a,b in product(simple,repeat=2)),
                ((c,a,b) for c in [0,2,3,4,5,6,7,8] for a,b in product(simple,repeat=2) if a or b))
    for c,a,b in lines:
        x=[c,a,b]
        curve=univar(F,x)
        pivot=univar(N[0],x)
        grid=[Q(i,4) for i in range(-48,49)] if c==1 else [Q(i,8) for i in range(-140,141)]
        vals=[horner(curve,j) for j in grid]
        for i in range(1,len(grid)):
            if vals[i-1]*vals[i]>=0:
                continue
            lo,hi=grid[i-1],grid[i]
            if signed_interval(pivot,lo,hi)<0:
                continue
            for _ in range(64):
                mid=(lo+hi)/2
                y=horner(curve,mid)
                if not y:
                    lo=hi=mid
                    break
                if y*vals[i]<0:
                    lo=mid
                else:
                    hi=mid
            if signed_interval(pivot,lo,hi)>0:
                assert horner(curve,lo)*horner(curve,hi)<=0
                return x,lo,hi
    raise ValueError('no real line witness')

def real(F,N,funcs,characters):
    x,lo,hi=real_line(F,N)
    def sign(P):
        s=signed_interval(univar(P,x),lo,hi)
        assert s
        return s
    assert sign(N[0])==1
    summary=[]
    for h in I:
        classes=[[],[]]
        for i in I:
            E,vec,q,k=funcs[i,h]
            sign(q)
            if k>0:
                s=sign(E)
                plus,minus=s,s
            else:
                W=linear([(vec[j],N[j*6]) for j in J])
                s=sign(W)
                plus,minus=s,-s
            for arr,s in zip(classes,(plus,minus)):
                arr.append(int(s<0))
        pos,neg=[signs_products(arr,0,characters) for arr in classes]
        assert pos==neg
        summary.append(pos)
    return summary,x,lo,hi

def check_one(row,c,blk):
    F,N,funcs,characters=prep(row,c,blk)
    primes=blk['support']
    locals_=blk['local_rows']
    assert sorted(t['p'] for t in locals_)==primes
    total,line,left,right=real(F,N,funcs,characters)
    pairing=c['pairing']
    assert total[0]['eps_2']==pairing['real_contribution']
    for rec in blk['real_rows']:
        for hp in rec['hyperplanes']:
            for sh in hp['sheets']:
                assert sh['products']==total[hp['hyperplane']]
    minimum=float('inf')
    for rec in locals_:
        sums,m=finite(rec,F,N,funcs,characters)
        minimum=min(m,minimum)
        assert sums[0]['eps_2']==pairing['prime_contributions'][str(rec['p'])]
        for h in I:
            for label in LABELS:
                total[h][label]*=sums[h][label]
    target={label:(-1 if label=='eps_2' else 1) for label in LABELS}
    assert [target]*4 == total == blk['global_products']
    matrix=[[(-1 if {i,j}=={5,6} else 1) for j in range(7)] for i in range(7)]
    assert matrix==pairing['full_matrix'] and [r[4:] for r in matrix[4:]]==pairing['matrix']
    ct_rank=rank(sum((s==-1)<<i for i,s in enumerate(r)) for r in matrix)
    assert ct_rank==2 and 7-4-ct_rank==1
    assert c['conclusion']==dict(dim_selmer=7,dim_j2=4,ct_rank=2,rank_lower=1,rank_upper=1,status='RANK_ONE')
    print(row['id'],len(c['selmer']['support']),len(primes),len(primes)-len(c['selmer']['support']),
          minimum,ct_rank,1,*line,str(left),str(right),flush=True)
    return len(primes),minimum

def main():
    sup=Path(sys.argv[1])
    if len(sys.argv)==2:
        data=cases(sup)
        label='paper253'
    elif len(sys.argv)==4 and sys.argv[2]=='--extra':
        data=extras(sup,Path(sys.argv[3]))
        label='additional'
    else:
        raise SystemExit('usage: python3 audit.py SUPPLEMENT [--extra RETRY_DIRECTORY]')
    print('id selmer_primes ct_primes added min_excess ct_rank mw_rank x0 x1 x2 x3_lower x3_upper')
    counts=[check_one(*case) for case in data]
    total=sum(n for n,_ in counts)
    print(label,'OK rows',len(counts),'sections',16*len(counts),'finite_places',total,
          'min_excess',min(m for _,m in counts),'finite_Hilbert_symbols',2*16*7*total,
          'real_Hilbert_symbols',2*16*7*len(counts))

if __name__=='__main__':
    main()
