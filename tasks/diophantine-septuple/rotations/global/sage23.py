"""Second implementation of the projection test, using SageMath group arithmetic."""
from sage.all import QQ,GF,EllipticCurve
import json,ast
from math import gcd
from functools import cache
from pathlib import Path
w=Path(__file__).resolve().parent
data=json.loads((w/'cert23.json').read_text())
rows=[ast.literal_eval(l)for l in (w/'pre23.txt').read_text().splitlines()]
R={(k,d):(QQ(x),QQ(y))for k,d,x,y in data['points']}
def projection(k,d,p):
    E=EllipticCurve(QQ,[-k*k,0])
    V=EllipticCurve(GF(p),[-k*k,0])
    assert V.cardinality()==p+1
    n=p+1
    while n%2==0:n//=2
    P=E(*R[k,d])
    assert (P[0]==0 and d==2) or ((-P[0]).is_square() and (-(P[0]-k)*2*k*d).is_square())
    pool={n*V(P)}
    for x,y in data['bases'][str(k)]:
        Q=2*n*V(E(QQ(x),QQ(y)))
        pool={B+j*Q for B in pool for j in range(int(Q.order()))}
    return {int(P[0]) for P in V if P and n*P in pool}
def step(p,old,tests):
    X={(k,d):projection(k,d,p) for k,d in tests}
    F=GF(p)
    ring=[(c,s) for c in F for s in F if c*c+s*s==1]
    assert len(ring)==p+1
    @cache
    def allowed(k,d):
        A=set()
        for c,s in ring:
            if k%p==0:
                if c!=0:continue
            elif not (c/k).is_square():continue
            if not (2*(1+c if c!=-1 else 1-c)/d).is_square():continue
            if (k,d) in X and int(-k*c) not in X[k,d]:continue
            A.add((int(c),int(s)))
        return A
    def exists(row,chosen):
        if not row:return True
        k,d=row[-1]
        for c,s in allowed(k,d):
            if all(((a*c+b*s)%p,(b*c-a*s)%p) in allowed(k*h//gcd(k,h)**2,d*e//gcd(d,e)**2)
                   for h,e,a,b in chosen):
                if exists(row[:-1],chosen+[(k,d,c,s)]):return True
        return False
    return [t for t in old if exists(t,[])]
assert len(rows)==116
for q,tests in data['tests'].items():
    rows=step(int(q),rows,tests)
    print(q,len(rows),flush=True)
assert rows==[]
print('SAGE all 116 lists excluded')
