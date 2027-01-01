"""Independent verification with SageMath 10.10. No web, search files or serialized Sage objects."""
from sage.all import *
from pathlib import Path
import json
if not __debug__:
    raise RuntimeError("Enable assertions")
proof.all(True)
ROOT = Path(__file__).resolve().parent
# Run 228 rev 2: key, T1, T2, T3.
rows = [
    (1601,1289,'-34890593/2174640','2067200/94719963','-39225069/2433520'),
    (65641,145609,'311168600501/36154782300','169725029760000/21635442100447','5120898419/10246220688'),
    (730757,855685,'1748639386655/395877932736','103547192320/31961118909','1376665812/12017298865')]
def model(row,iso):
    X,r,a,b,c = map(QQ,row)
    p,m,R = b*c,a*b*c,r/X
    k = 1+p
    assert R**2 == k and all((1+t).is_square() for t in [a*b,a*c])
    assert (a*b-p)*(a*c-p) == k**2
    B = m*m-p
    assert B.is_square() and B!=k and B>4*p*p*k
    ratio = (1+m*m+4*p*k)*B.sqrt()/(2*R**3*m*m)
    n,s = ratio.numerator(),ratio.denominator()
    assert n>s>0 and (n*n-s*s).is_square()
    h = (n*n-s*s).sqrt()
    # Check the rational change of variables from the four-factor quartic.
    W = PolynomialRing(QQ,'Z').gen()
    den = p*W+B
    om, q2, de = 1+m*m+4*p*k, 2*R**3*m*m/B.sqrt(), B-4*p*p*k
    assert R>0 and q2>0 and om/n==q2/s
    assert k*m*m*de!=0
    w = k*m*m*(W+4*p*k)/den
    x2 = -om*w
    quartic = (1+m*m-W)*((1+m*m)*W-4*k*B)*(W+4*p*k)*den
    assert (om*k*m*m*de/(B.sqrt()*den**2))**2*quartic == x2*(x2+om**2)*(x2+q2**2)
    e = [ZZ(0),-n*n,-s*s]
    if iso:
        e = [ZZ(0),-(n-h)**2,-(n+h)**2]
        assert -sum(e)==2*(n*n+h*h) and e[1]*e[2]==(n*n-h*h)**2
    print('row',row[:2],'n,s',n,s,'isogenous',iso)
    return e

def curve(E):
    return EllipticCurve([0,-sum(E),0,E[1]*E[2],0])

def local_bits(d,p):
    if p==-1:return [int(d<0)]
    v=d.valuation(p)
    u=d//p**v
    if p==2:return [v%2,((u-1)//2)%2,((u*u-1)//8)%2]
    return [v%2,int(kronecker(u,p)<0)]

def delta(x,e):
    return [x-u if x!=u else prod(x-v for v in e if v!=u) for u in e]

def local_image(e,p):
    m=1 if p==-1 else (3 if p==2 else 2)
    V=VectorSpace(GF(2),2*m)
    def image(d):
        return V(local_bits(d[0],p)+local_bits(d[1],p))
    def candidates():
        yield from e
        for a in range(1,150):
            for z in e:
                n=max((z-t).valuation(p) for t in e if t!=z) if p!=-1 else 0
                for k in range(n+6):
                    for u in [a,-a]:
                        yield z+u*p**k
    L=V.zero_subspace()
    for x in candidates():
        d=delta(x,e)
        if not any(local_bits(prod(d),p)) and image(d) not in L:
            L+=V.span([image(d)])
            if L.dimension()==m:
                return image,L.basis_matrix().right_kernel_matrix()
    raise ArithmeticError(p)

def sel(e):
    S=[ZZ(-1)]+sorted({ZZ(2)}.union(*(abs(e[i]-e[i-1]).prime_divisors() for i in range(3))))
    cols=[(t,ZZ(1)) for t in S]+[(ZZ(1),t) for t in S]
    equations=[]
    for p in S:
        enc,N=local_image(e,p)
        equations.extend(list(N*matrix(GF(2),[enc(x) for x in cols]).transpose()))
    A=matrix(GF(2),equations)
    print('Sel2',A.ncols(),'-',A.rank(),'=',A.right_nullity())
    def vec(d):
        dd=list(map(ZZ,d))
        assert len(dd)==3 and prod(dd).is_square() and prod(dd)
        assert all(set(abs(x).prime_divisors())<=set(S) or set(abs(x.squarefree_part()).prime_divisors())<=set(S) for x in dd)
        v=vector(GF(2),[int(x<0) if p==-1 else x.valuation(p)%2 for x in dd[:2] for p in S])
        assert A*v==0
        return v
    T=[vec(delta(z,e)) for z in e]
    # y^2=x(x+n^2)(x+s^2), x=n*s halves (0,0).
    x=(e[1]*e[2]).sqrt()
    P=curve(e)(x,prod(delta(x,e)).sqrt())
    assert 2*P==curve(e)(0,0)
    T.append(vec(delta(x,e)))
    assert matrix(T).rank()==2
    return S,A.right_nullity(),T,vec

def rank_two():
    e=model(rows[0],False)
    S,dim,T,vec=sel(e)
    assert dim==4
    data=[('68370690978217639422112228901676158959007362493231/111296231195259124671555004887056929',
           '3335561398361317402889429990456210897146230214150972955497932058280568338400/37129635621538539172190057248642908628121918646440783',(923039,191698,102638)),
          ('95453083344088088833377681751656464415296/11085008954672833007874601',
           '46931122489914124708837889015347160206685264488240975907291352/36906602933671802521922061528262253099',(41,73,2993))]
    for a,b,d in data:
        x,y=QQ(a),QQ(b)
        assert y**2==prod(x-t for t in e)
        assert all(((x-z)/t).is_square() for t,z in zip(d,e))
        T.append(vec(d))
    assert matrix(T).rank()==4
    print('1601 two exact points, independent modulo torsion and doubling. rank = 2')

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def triple(U,i):
    return [U[(i+1)%3],U[(i+2)%3],U[3]]
def unit(a,S):
    if a==0:return False
    for p in S[1:]:a/=p**a.valuation(p)
    return abs(a)==1
def sign_at(u,b,p):
    # Hilbert symbol of a p-adic value and an integer, also checked in Sage.
    assert u and u.precision_relative()>=8 and b
    k=3 if p==2 else 1
    a=ZZ(u.unit_part().residue(k))
    i,j=u.valuation(),b.valuation(p)
    v=b//p**j
    if p==2:
        m=(a-1)*(v-1)//4+i*((v*v-1)//8)+j*((a*a-1)//8)
        sign=1 if m%2==0 else -1
    else:
        m=i*j*((p-1)//2)+i*int(kronecker(v,p)<0)+j*int(kronecker(a,p)<0)
        sign=1 if m%2==0 else -1
    assert hilbert_symbol(u.lift(),b,p)==sign
    return sign

def testdata(name,e,S,vec,row,use_iso):
    raw=json.loads((ROOT/(name+'.json')).read_text())
    assert raw['x']==row[0] and raw['model']==(2 if use_iso else 0)
    d,b,c=[list(map(ZZ,raw[k])) for k in ['d','b','c']]
    assert min(b)>0 and all(unit(QQ(x),S) for x in d+c)
    M=[matrix(QQ,t) for t in raw['M']]
    N=[c[i]*m.inverse() for i,m in enumerate(M)]
    for i,m in enumerate(M):
        j,k=(i+1)%3,(i+2)%3
        D=diagonal_matrix(QQ,[d[j],-d[k],e[j]-e[k]])
        H=m.transpose()*matrix(QQ,[[0,0,1],[0,-2,0],[1,0,0]])*m
        assert H==H[0,0]/d[j]*D
        assert unit(QQ(m.denominator()),S) and unit(m.det(),S)
    R=PolynomialRing(QQ,'z',4)
    Z=R.gens()
    def mat(q):
        return matrix(QQ,[t.gradient() for t in q.gradient()])/2
    data={}
    for i,j,A,B,r,H in raw['ell']:
        assert i!=j and i in (0,1) and j in range(3) and (i,j) not in data
        k,l=(i+1)%3,(i+2)%3
        a,m,u=dot3(N[k],Z[:2])
        n,g,v=dot3(N[l],Z[2:])
        U=[None,None,None,u]
        U[l],U[i],U[k]=a,m,g
        J=R.ideal([m-n,u-v])
        A,B,H=[list(map(QQ,t)) for t in [A,B,H]]
        r=QQ(r)
        assert r!=0 and not r.is_square()
        L=QuadraticField(r,'w')
        root=L.gen()*QQ((e[j]-e[i])/d[i]/r).sqrt()
        assert mat(u-v).det()!=0
        cone=mat(m-n)-root*mat(u-v)
        tangent=vector(L,A)+L.gen()*vector(L,B)
        assert cone.rank()==3 and tangent
        point=cone.solve_right(tangent)
        assert point*cone*point==0
        Q=dot(M[i][0],triple(U,i))/c[i]
        h=dot(H,U+[x*y for x in Z[:2] for y in Z[2:]])
        assert not J.reduce(h*h-Q*(dot(A,Z)**2-r*dot(B,Z)**2))
        assert all(t in ZZ for t in A+H) and any(B)
        assert gcd(A+H)==1 and len(A)==len(B)==4 and len(H)==8
        data[i,j]=(A,B,r,H)
    assert set(data)=={(i,j) for i in (0,1) for j in range(3) if i!=j and b[1-i]!=1}
    assert set(map(ZZ,raw['seeds']))==set(S)
    hits=[]
    for p in S:
        seed=raw['seeds'][str(p)]
        K=RealIntervalField(2048) if p==-1 else Qp(p,prec=180)
        def root(t,key):
            if p==-1:
                assert t>0
                return -t.sqrt() if key else t.sqrt()
            assert t and t.precision_relative()>=5 and t.is_square()
            z=t.sqrt()
            w=K(QQ(key))
            if (w-z).valuation()<w.valuation()+3:z=-z
            assert z.valuation()==w.valuation() and (z-w).valuation()>=w.valuation()+3
            return z
        z=K(QQ(seed[0]))
        x=d[0]*z*z+e[0]
        U=[z]+[root((x-e[i])/d[i],seed[i]) for i in (1,2)]+[K(1)]
        scale=c[0]/dot(M[0][0],triple(U,0))
        U=[scale*z for z in U]
        Y=[]
        for i in range(3):
            t=triple(U,i)
            f=dot(M[i][0],t)/c[i]
            s=K(1) if i==0 else root(f,0 if p==-1 else seed[2+i])
            v=dot(M[i][1],t)/(s*c[i])
            for got,want in zip(M[i],[s*s,s*v,v*v]):
                diff=dot(got,t)-c[i]*want
                assert (0 in diff) if p==-1 else (diff==0)
            Y.append([s,v])
        if p==-1:continue
        # Test all four deck translates over the selected local point of D.
        signs=[]
        for a0,a1 in [(1,1),(1,-1),(-1,1),(-1,-1)]:
            ys=[Y[0],[a0*w for w in Y[1]],[a1*w for w in Y[2]]]
            hprod=1
            for i in (0,1):
                if b[1-i]==1:continue
                z=ys[(i+1)%3]+ys[(i+2)%3]
                ext=U+[x*y for x in z[:2] for y in z[2:]]
                value=K(1)
                for j in range(3):
                    if j==i:continue
                    A,B,r,H=data[i,j]
                    value*=dot(A,z)+dot(H,ext)/ys[i][0]
                assert value and value.precision_relative()>=8
                hprod*=sign_at(value,b[1-i],p)
            signs.append(hprod)
        assert len(set(signs))==1
        if hprod==-1:hits.append(p)
    assert hits=={
        "first":[7,23,31,239,619], "reverse":[31,97,80831],
        "third":[599,385493], "third-reverse":[2,5,23,239],
        "iso":[599,877,3593,385493], "iso-reverse":[7,673],
    }[name]
    print(name, 'nontrivial local symbols', hits,'parity',len(hits)%2)
    return vec(d),vec(b),len(hits)%2
def dot3(M,t):
    a,b=t
    return [dot(r,[a*a,a*b,b*b]) for r in M]
def pairing(row,use_iso,names,want):
    e=model(row,use_iso)
    S,dim,T,vec=sel(e)
    if use_iso:assert dim==4
    else:assert dim==6
    x,y,h=testdata(names[0],e,S,vec,row,use_iso)
    yy,xx,g=testdata(names[1],e,S,vec,row,use_iso)
    assert xx==x and yy==y and g==h==want
    assert matrix(T+[x,y]).rank()==4
    if want:print('65641 nonzero higher pairing. rank = 0')
    elif use_iso:print('730757 isogenous model: Sel2 modulo torsion lifts to Sel8. Rank in [0,2].')
    else:print('730757 original model: zero higher pairing on the displayed lifts.')
def check_rows(path):
    import hashlib, csv, io
    buf=Path(path).read_bytes()
    assert hashlib.sha256(buf).hexdigest()=='448618e0d5207a44a66fd772c153a0e0d78a53ed31a8dd5163945eee9bb838c4'
    table=list(csv.DictReader(io.StringIO(buf.decode())))
    assert len(table)==46
    for X,r,*abc in rows:
        matches=[w for w in table if int(w['X'])==X and int(w['r'])==r]
        assert len(matches)==1
        assert [matches[0][k] for k in ('T1_vertex','T2','T3')]==abc
    print('Run 228 rev 2: all three keys and triples match.')

if __name__=='__main__':
    import sys
    if len(sys.argv)>2:raise SystemExit('Usage: python3 -B verify.py [bases.csv]')
    if len(sys.argv)==2:check_rows(sys.argv[1])
    rank_two()
    pairing(rows[1],True,['first','reverse'],1)
    pairing(rows[2],False,['third','third-reverse'],0)
    pairing(rows[2],True,['iso','iso-reverse'],0)
