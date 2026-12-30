from sage.all import QQ,PolynomialRing
from olive import entries
from itertools import combinations
from collections import Counter
ring=PolynomialRing(QQ,'k')
K=ring.fraction_field()
k=K.gen()
x,f=entries(k)
assert f.numerator().degree()==4 and f.numerator().is_squarefree()
assert len(set(x))==7 and 0 not in x
assert all((1+x[i]*x[j]).is_square() or ((1+x[i]*x[j])/f).is_square() for i,j in combinations(range(7),2) if (i,j)!=(5,6))
def branch(r,kind):
    if not r:return -1
    n=r.numerator()*r.denominator()
    # product of distinct odd-multiplicity finite factors, then remove f factors
    if n.degree()<=0:return 0
    z=ring.one()
    for b,e in n.squarefree_decomposition():
        if e%2:z*=b
    return (z.degree()-z.gcd(f.numerator()).degree()+z.degree()%2)*(1 if kind else 2)
def split(v):
    if v.is_square():return (v.sqrt(),0)
    assert (v/f).is_square()
    return ((v/f).sqrt(),1)
def tryone(T):
    a,b,c=(x[i] for i in T)
    A=a*b*c;B=a*b+b*c+a*c
    F=lambda t:(1+a*t)*(1+b*t)*(1+c*t)
    def pair(t,u):
        h=A*(t-u)**2
        if not h:
            assert F(t)
            D=3*A*t*t+2*B*t+a+b+c
            yield D**2/(4*A*F(t))-B/A-2*t,0
            yield None,0
            return
        y,e=split(F(t)*F(u))
        M=(F(t)+F(u))/h-B/A-t-u
        N=2*y/h
        if e:yield M,N
        else:
            yield M+N,0
            yield M-N,0
    other=[j for j in range(5) if j not in T]
    points=[-1]+other+[5,6]
    for h in list(combinations(points,3))+[(i,i,j) for i in points for j in points]:
        terms=[x[t] if t!=-1 else K(0) for t in h]
        j0=next(i for i in range(3) if (F(terms[i])*F(terms[(i+1)%3])).is_square())
        terms=terms[j0:]+terms[:j0]
        for i,(p,v) in enumerate(pair(terms[0],terms[1])):
            if p is None:continue
            assert not v
            for j,(u,v) in enumerate(pair(p,terms[2])):
                m=2 if v else 1
                for l in (5,6):
                    keep=range(7)
                    if u is None or (not v and (not u or u in [x[s] for s in keep])):
                        yield T,i,j,h,l,m,'degenerate',()
                        continue
                    tests=[]
                    for t in other+[l]:
                        r=1+x[t]*u
                        if v:r=r*r-f*(x[t]*v)**2
                        tests.append(branch(r,bool(v)))
                    yield T,i,j,h,l,m,'branched' if max(tests)>0 else 'open',tuple(tests)
if __name__=='__main__':
    C=Counter()
    H=Counter()
    second=[]
    largest=[]
    for T in combinations(range(5),3):
        for rec in tryone(T):
            C[rec[-2]]+=rec[-3]
            if rec[-1]:
                H[sum(t>0 for t in rec[-1])]+=rec[-3]
                second.append(sorted(rec[-1])[1])
                largest.append(max(rec[-1]))
            print(rec)
    print(C)
    print("positive branch bounds per slot",H)
    print("minimum middle and maximum bounds",min(second),min(largest))
    assert C=={"branched":1676,"degenerate":124}
    assert H=={2:67,3:1609}
    assert (min(second),min(largest))==(16,28)
