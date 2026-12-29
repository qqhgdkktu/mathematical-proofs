"""Additional checks with SageMath. No imports from the search programs."""
from sage.all import QQ,GF,EllipticCurve,Matrix,prime_range
from math import gcd
from itertools import product
rows=[
 (151,[(13,26),(323,34),(935,17),(1045,2),(4199,221),(12155,442),(13585,13)]),
 (7,[(65,130),(1463,2),(1615,170),(4199,221),(6545,85),(17017,442),(95095,65)])]
data={
323:('-5776/25','428868/125',130,[('7225/16','429165/64'),('8993/16','697935/64')]),
935:('-27225/289','44358600/4913',122,[('-27225/289','44358600/4913')]),
1045:('0','0',0,[('4225/4','39975/8')]),
1615:('-636804/10201','13136917794/1030301',0,[('73702225/1764','632260739825/74088')])}
def agreement(p,row):
    F=GF(p)
    one=F(1)
    n=(p+1)//8
    points=[(c,s) for c in F for s in F if c*c+s*s==1]
    assert len(points)==p+1
    loose={};tight={}
    for k,d in row:
        choices=[]
        for c,s in points:
            if k%p==0:
                if c:continue
            elif not (c/k).is_square():continue
            if not ((2*(1+c) if c!=-1 else 2*(1-c))/d).is_square():continue
            choices.append((c,s))
        loose[k]=set(choices)
        if k not in data:
            tight[k]=set(choices);continue
        X,Y,need,gs=data[k]
        E=EllipticCurve(QQ,[-k*k,0]);V=EllipticCurve(F,[-k*k,0])
        assert V.cardinality()==p+1
        assert n*V(E(QQ(X),QQ(Y)))==V(need,0)
        for x,y in gs:assert (2*n)*V(E(QQ(x),QQ(y)))==0
        tight[k]={(c,s) for c,s in choices if n*V.lift_x(-k*c)==V(need,0)}
    # Fixed order rather than smallest domain. Require all products with earlier choices.
    def go(dom,j,L):
        if j==len(row):return True
        k,d=row[j]
        for c,s in dom[k]:
            if all((a*c+b*s,b*c-a*s) in dom[h*k//gcd(h,k)**2] for h,a,b in L):
                if go(dom,j+1,L+[(k,c,s)]):return True
        return False
    assert go(loose,0,[]) and not go(tight,0,[])
    print('SAGE projections',p,[len(tight[k]) for k,d in row],'joint True -> False')
for p,row in rows:agreement(p,row)
d=91417
E=EllipticCurve(QQ,[-d*d,0])
F=GF(17)
V=EllipticCurve(F,[-d*d,0])
A=V(E(QQ(17696332161)/67600,QQ(2205893726550591)/17576000))
B=V(E(QQ(51182331783765625)/319944769,QQ(11579239338229390641177000)/5722852083103))
assert V.cardinality()==16 and all(4*P==0 for P in V)
X={int((B+2*i*A+2*j*B)[0]) for i,j in product(range(4),repeat=2)}
assert X=={0,9} and d%17 not in X
print('SAGE 91417',sorted(X),'required',d%17)
for p in prime_range(3,102):
    F=GF(p)
    dirs=[(x,F(1)) for x in F]+[(F(1),F(0))]
    C=Matrix([[0 if a*c+b*d==0 else 1 if (a*c+b*d).is_square() else -1 for a,b in dirs] for c,d in dirs])
    assert C*C.transpose()==p*C.parent().one()
print('projective identity for',len(prime_range(3,102)),'odd primes through 101')
