"""Optional uncancelled calculation using cypari2. Compare whole base list."""
from enumerate_bases import Q,canonical,order_three,H
from cypari2 import Pari
import sys
gp=Pari()
roots=set()
cnt=0
for row in sys.stdin:
    A,B,C,D,m,n=map(int,row.split())
    a,b=Q(A,B),Q(C,D)
    assert a>=abs(b) and a!=b and 1+a*b==Q(m,n)**2
    U,V=A*D,C*B
    poly=gp.Pol([V*m*m,2*V*m*m,(V-U)*(m*m-n*n),-2*U*m*m,-U*m*m])
    for f,e in zip(*gp.factor(poly)):
        if f.poldegree()!=1:continue
        z=Q(str(-f.polcoef(0)/f.polcoef(1)))
        assert z not in (0,-1)
        c=((Q(m,n)*(1+1/z))**2-1)/b
        if c and c not in (a,b):
            T=canonical((a,b,c))
            assert order_three(T)
            roots.add(T)
    cnt+=1
assert cnt==507682
assert sorted(roots,key=lambda T:(min(map(H,T)),T))==[tuple(map(Q,l.split())) for l in open('bases.txt')]
print('PARI factorization checked',cnt,'uncancelled cases and recovered',len(roots),'bases.')
