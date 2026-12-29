from sage.all import QQ, GF, Integers, hilbert_symbol
from itertools import product
A=QQ(-18262840455)/8542647152*QQ(23616519680)/52002574233
m=-A*141795157/66336720
N=1+m*m
K=4*(1+A)*(m*m-A)
O=N+4*A*(1+A)
R=QQ(-158269951490)/115471228927
S=QQ(-210240036223)/115471228927
D=(N*N-K).sqrt()
assert R*R+S*S==O
for p in (2,5,13,19):
    f=Integers(16) if p==2 else GF(p)
    pairs=[]
    for T in ( [f(1)] if p==2 else [f(1),f(0)] ):
        for g in f if T else [f(1)]:
            for h in f:
                if g*g+h*h!=f(O)*T*T: continue
                for w in f:
                    if w*w+f(N)*g*g!=f(D)**2*T*T: continue
                    u=[f(O)*T+a*(f(R)*g+f(S)*h) for a in (1,-1)]
                    v=[f(D)*T+a*w for a in (1,-1)]
                    good=lambda c: int(c)%(4 if p==2 else p)
                    signs={hilbert_symbol(int(a)*int(b),1235,p) for a,b in product(u,v) if good(a) and good(b)}
                    assert signs=={(-1 if p==13 else 1)}
                    pairs.append(signs)
    print(p,len(pairs),pairs[0])
