"""Exact check for one unknown extension, Python with gmpy2 and cypari2.
Usage: python3 check.py input109.csv results.csv
The six input positions are 1,...,6. The unknown seventh value has no fixed rank.
T, X and D denote that it is respectively an anchor, a member of the marked pair,
or an unused index. FG, GG specify the collision tested. No ordering or interval
exclusion is used for the two unused indices, even if they have opposite signs.

For a collision the normalized equations at the shared root require the
abscissae of M'+N and M'-N to be ku and kv, with (u,v) = (d,-1/d)
or (-1/d,-1/e). The secant polynomial coeff(T,u,v) therefore vanishes
at L = X(2N). If L is unknown, eliminate it by the resultant with
coeff(T,x,y). For known L use its value directly. A candidate extension
must be rational, nonzero, distinct and pass all six square tests.
If L = 1, the section R(S) vanishes. reg() checks every quartet in
the input, proving that S then contains no unknown entry. The CSV lists
each exception with the input indices of T and the pair x,y.
Only conditional statements about hypothetical seventh entries are made.
"""
import csv, sys, hashlib
from collections import Counter
from itertools import combinations as choose, product
from math import prod
from gmpy2 import mpq as Q, isqrt
from cypari2 import Pari
pari=Pari()
z=pari('x')
def square(v):
    return v.numerator.is_square() and v.denominator.is_square()
def root(v):
    assert square(v)
    return Q(isqrt(v.numerator),isqrt(v.denominator))
def valid(r,B):
    return r!=0 and r not in B and all(square(1+r*b) for b in B)
def split_f(T):
    """Check all four half-abscissae for L=1 and the leading square of F."""
    a,b,c=T
    k=a*b*c
    s=a+b+c
    t=a*b+a*c+b*c
    u,v,w=(root(1+r*q) for r,q in choose(T,2))
    ns={1+i*u*v+j*u*w+i*j*v*w for i,j in product((-1,1),repeat=2)}
    assert len(ns)==4
    for n in ns:
        f=(n+a*b)*(n+b*c)*(n+a*c)
        assert f>0 and square(f) and (n*n-k*s)**2-4*k*k*(2*n+t)==4*f
        A=k*k+n*n
        B=-2*k*k*n-2*n*k*s-4*k*k
        C=k*k*n*n+k*k*s*s-4*k*k*(n+t)
        assert B*B==4*A*C and square(A)
    return ns

def coeff(T,u,v):
    """Coefficients of the two secant abscissae for the pair u,v."""
    a,b,c=T
    s=a+b+c
    t=a*b+b*c+c*a
    k=a*b*c
    return ((u-v)**2, -2*(2+s*(u+v)+2*t*u*v+k*u*v*(u+v)), (k*u*v-s)**2-4*(k*(u+v)+t))
def reg(B):
    for T in choose(B,4):
        s,t,u,v=[sum(prod(r) for r in choose(T,k)) for k in range(1,5)]
        A=(1-v)**2
        C=s*(1+v)+2*u
        K=s*s-4*(1+t+v)
        assert C*C-A*K==4*prod(1+a*b for a,b in choose(T,2))
        if A:
            delta=root(C*C-A*K)
            rs={(C-delta)/A,(C+delta)/A}
        else:
            assert C or K
            rs={K/(2*C)} if C else set()
        for r in rs:
            assert A*r*r-2*C*r+K==0
            yield r

def roots(f):
    if f==0:
        return None
    if f.poldegree()<=0:return []
    factors=f.factor()
    rs=[]
    for j in range(factors.nrows()):
        h=factors[j,0]
        if h.poldegree()==1:
            r=-h.polcoef(0)/h.polcoef(1)
            assert f.subst(z,r)==0
            rs.append(Q(str(r)))
    return rs

stats=Counter()
def check(B,row,case,T,x,y,d,e,L=None):
    stats[case+' candidates']+=1
    if case=='D FG':
        case+=' at 1' if L==1 else ' below 1'
    def gp(q):
        return z if q is None else pari(str(q))
    T=list(map(gp,T))
    x,y,d,e=map(gp,(x,y,d,e))
    i,j=(-1/d,-1/e) if case.endswith('GG') else (d,-1/d)
    a,b,c=coeff(T,i,j)
    if L is not None:
        w=gp(L)
        f=a*w*w+b*w+c
    else:
        A,B1,C=coeff(T,x,y)
        f=(a*C-A*c)**2-(a*B1-A*b)*(b*C-B1*c)
    # Clearing a variable denominator can only add the candidate z=0.
    f=f.numerator()
    rs=roots(f)
    if rs is None:
        print("IDENTICAL",row,case,T,x,y,d,e,flush=True)
        stats[case+' identity']+=1
        return
    stats[case+' degree '+str(f.poldegree())]+=1
    stats[case+' roots']+=len(rs)
    for r in rs:
        if r and r not in B:
            stats[case+' outside']+=1
        if valid(r,B):
            print("OPEN",row,case,r,flush=True)
            stats[case+' open']+=1

def calculate(row,B):
    n1=n0=ns=m=0
    exceptional=[]
    known_regular=Counter()
    root_set=set()
    zero=sum(1+a*b==0 for a,b in choose(B,2))
    if zero:print("zero edge",row,flush=True)
    stats['zero edges']+=zero
    for r in reg(B):
        stats['regular roots']+=1
        if r and r not in B:
            root_set.add(r)
            stats['external regular roots']+=1
            if valid(r,B):raise ValueError((row,r))
    stats['distinct external roots per row']+=len(root_set)
    for k in [2,3]:
        for P in choose(B,k):
            U=tuple(v for v in B if v not in P)
            # At any shared root the normalized G_t is a square for every
            # known anchor t. For a known triple also require a split G_v.
            h={v:v*prod(v-t for t in P) for v in U}
            good={v:(k==2 or square(h[v])) for v in U}
            fg={v:good[v] and all(square((1-t/v)*(1+t*v)) for t in P) for v in U}
            gg=lambda d,e:good[d] and good[e] and all(square((1-t/d)*(1-t/e)) for t in P)
            if k==2:
                for x,y in choose(U,2):
                    d,e=(v for v in U if v!=x and v!=y)
                    T=P+(None,)
                    for v in (d,e):
                        if fg[v]:check(B,row,'T FG',T,x,y,v,None)
                    if gg(d,e):check(B,row,'T GG',T,x,y,d,e)
                    m+=1
            else:
                for u in U:
                    v,w=(r for r in U if r!=u)
                    for d in (v,w):
                        if fg[d]:check(B,row,'X FG',P,u,None,d,None)
                    if gg(v,w):check(B,row,'X GG',P,u,None,v,w)
                    m+=1
                    a,b,c=coeff(P,v,w)
                    L=(-b+root(b*b-4*a*c))/(2*a)
                    assert a*L*L+b*L+c==0
                    # The plus sign gives the difference of the upper points.
                    j=prod(P)
                    heights=[root(prod(1+t*z0 for t in P)) for z0 in (v,w)]
                    assert L==(sum(heights)/(v-w))**2-j*(v+w)-sum(i*q for i,q in choose(P,2))
                    if a+b+c==0:
                        known_regular[u]+=1
                    if L==1:
                        n1+=1
                        ns4=split_f(P)
                        stats['split F halves']+=len(ns4)
                        code=lambda vals:''.join(str(B.index(v)+1) for v in vals)
                        exceptional.append(code(P)+'|'+code((v,w)))
                        if 1+v*w==0:
                            stats['L=1, qxy zero']+=1
                            print('zero qxy with double F',row,exceptional[-1],*(str(v) for v in sorted(ns4)))
                    elif L<1:n0+=1
                    if square(1-L):
                        if L<1:ns+=1
                        check(B,row,'D FG',P,v,w,None,u,L)
                    if fg[u]:check(B,row,'D known FG',P,v,w,u,None,L)
                    if good[u]:check(B,row,'D GG',P,v,w,None,u,L)
                    m+=1
    assert m==210
    assert all(v==10 for v in known_regular.values())
    stats['regular known five-sets']+=len(known_regular)
    stats['regular sets '+str(len(known_regular))+' L=1 '+str(n1)]+=1
    return n1,n0,ns,zero,210-n1,len(known_regular),' '.join(exceptional)

def main(src,out):
    digest=hashlib.sha256(open(src,'rb').read()).hexdigest()
    print("input",digest,flush=True)
    assert digest=='d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    stats.clear()
    seen=set()
    dist=Counter()
    with open(src,newline='') as f, open(out,'w',newline='') as g:
        writer=csv.writer(g)
        writer.writerow(['id','L_equal','L_less','L_less_square','zero_edges','genus_five','regular_five_sets','T|xy_at_L1'])
        for n,r in enumerate(csv.DictReader(f)):
            label=r['id']
            B=tuple(map(Q,r['entries'].split()))
            assert label==f'S{n:04}' and len(B)==len(set(B))==6 and 0 not in B
            assert B==tuple(sorted(B)) and B not in seen
            seen.add(B)
            assert all(square(1+a*b) for a,b in choose(B,2))
            a,b,c,d,*more=calculate(label,B)
            writer.writerow([label,a,b,c,d,*more])
            dist[a]+=1
            stats['L=1']+=a
            stats['L<1']+=b
            stats['L<1 square']+=c
            if n%500==0:print(n,dist,flush=True)
    print("rows",len(seen),"distribution",sorted(dist.items()))
    print("totals",sorted(stats.items()))
    assert len(seen)==4388 and sum(dist.values())==4388
    assert dist=={0:1130,4:1721,7:1,8:729,12:807}
    assert stats['zero edges']==stats['L=1, qxy zero']==1
    assert stats['L=1']==22407 and stats['L<1']==37308
    assert stats['split F halves']==4*22407
    assert stats['regular roots']==131633 and stats['distinct external roots per row']==87790
    expected=[171,6,16,4,22432,8,11]
    assert [stats[t+' candidates'] for t in ('T FG','T GG','X FG','X GG','D FG','D known FG','D GG')]==expected
    print('genus-five markings',210*len(seen)-stats['L=1'])
    assert not any(v for k,v in stats.items() if k.endswith(('open','identity')))
if __name__=='__main__':main(*sys.argv[1:])
