"""Close the two planes in focus.log. Run python3 last.py PATH_TO_CUBE."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import sys,os
if not __debug__:raise RuntimeError('Assertions required')
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
core=Path(sys.argv[1]).resolve() if __name__=='__main__' and len(sys.argv)>1 else (
    here if (here/'descent.py').exists() else here.parent/'cube')
sys.path.insert(0,str(core))
cwd=Path.cwd()
try:
    os.chdir(core)
    from boost import witness,index,add,mul,improved
    from sieve import direct,directed,primes,sieve
finally:
    os.chdir(cwd)
# A is on E', pi(A) and G are the ordered non-torsion entries on E.
case=[
 ((7,223,1561,1103,7721,245969,1721783),
  (0,0,0,0,0,0,0),5,1,31,(164738,67156852),
  (F(-2215139647,355216),F(76111044067233,211708736)),{2,16}),
 ((7,9143,64001,45223,316561,245969,1721783),
  (0,7,2,7,0,0,0),3,7,257,(164738,84675332),
  (F(30661041152,20449),F(5363945394227616,2924207)),{15,120})]
def check(P,a):
    if P is not None:
        x,y=P
        assert y*y==x*(x*x+a)
    return P
def aq(P,U,a):
    if P is None:return U
    if U is None:return P
    x,y=P
    u,v=U
    if x==u and y==-v:return None
    m=(3*x*x+a)/(2*y) if u==x else (v-y)/(u-x)
    z=m*m-x-u
    return check((z,m*(x-z)-y),a)
def mq(P,k,a):
    T=None
    for _ in range(k):T=aq(T,P,a)
    return T
def psi(P,D):
    if P is None or P[0]==0:return None
    x,y=P
    return check(((x*x-D*D)/x,y*(x*x+D*D)/(x*x)),4*D*D)
def pi(P,D):
    if P is None or P[0]==0:return None
    s,t=P
    return check(((s*s+4*D*D)/(4*s),t*(s*s-4*D*D)/(8*s*s)),-D*D)
def red(x,p):
    return p if x.denominator%p==0 else x.numerator*pow(x.denominator,-1,p)%p
def point(P,p):
    if P is None or red(P[0],p)==p:return None
    return red(P[0],p),red(P[1],p)
def square(x):
    assert x>0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator
def possible(D,A,H,p):
    a=4*D*D%p
    # Reductions are in a finite 2-group.
    counts=[0]*p
    for y in range(p):counts[y*y%p]+=1
    N=1+sum(counts[x*(x*x+a)%p] for x in range(p))
    assert N=={5:8,31:32,257:256}[p]
    U,V=point(A,p),point(H,p)
    assert mul(U,4,a,p) is None and mul(V,8,a,p) is None
    sets=[set(),set()]
    for m,n,e in product((1,3),range(8),range(2)):
        R=add(mul(U,m,a,p),mul(V,n,a,p),a,p)
        if e:R=add(R,(0,0),a,p)
        r=p if R is None else R[0]*pow(2*D,-1,p)%p
        sets[n%2].add(r)
    print('D',D,'q',p,'order',N,'even',sorted(sets[0]),'odd',sorted(sets[1]))
    return sets
def run():
    witness[7]=[(F(25),F(120))]
    assert index(7)==4
    controls=0
    for row,idx,ri,yi,q,A,G,expected in case:
        # Repeat the exact sieve in focus.py. Indices of u,v,w,uv,uw,vw,uvw are 1-based.
        qs=[2]+[p for p in primes(257) if p%8!=3]+[1103]
        live,_=sieve(row,qs)
        assert len(live)==4
        pools=[improved(d,223) for d in row]
        after=[(h,i) for h,i in live if directed(223,tuple(pools[j-1][i[j-1]] for j in h))]
        assert after==[((4,5,6,1,2,3,7),idx)]
        D=row[ri-1]
        A=tuple(map(F,A))
        a=4*D*D
        C=check(A,a)
        T=(F(0),F(0))
        L=pi(C,D)
        witness[D]=[L,G]
        assert index(D)==4 # delta(L)=(1,2), and full mod-2 basis including torsion
        H=psi(G,D)
        assert psi(L,D)==mq(A,2,a)
        assert pi(H,D)==mq(G,2,-D*D)
        five=possible(D,A,H,5)
        second=possible(D,A,H,q)
        start=direct(D,5)[idx[ri-1]]
        assert start=={1} and five==[{4},{1}]
        assert second[1]==expected
        X=direct(row[3],q)[idx[3]]
        Y=direct(row[yi-1],q)[idx[yi-1]]
        assert X==Y and 0 not in X and q not in X
        assert not {x*r%q for x in X for r in second[1]}.intersection(Y)
        print('u and ur',sorted(X),'r',sorted(second[1]),'intersection empty')
        # Positive controls on exact points for every coefficient residue.
        for m,n,e in product((1,3),range(8),range(2)):
            R=aq(mq(A,m,a),mq(H,n,a),a)
            if e:R=aq(R,T,a)
            r=R[0]/(2*D)
            square(r/D)
            square((1+r*r)/2)
            X0,Y0=pi(R,D)
            assert X0==D*(r+1/r)/2
            assert pi(R,D)==aq(mq(L,m,-D*D),mq(G,2*n,-D*D),-D*D)
            for p,pools in ((5,five),(q,second)):
                assert red(r,p) in pools[n%2]
                controls+=1
    print('CLOSED',len(case),'controls',controls)
if __name__=='__main__':run()
