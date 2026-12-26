"""Cross-check witnesses and look for the familiar torsion or regular substructures."""
from search import *
from math import prod

def reg(xs):
    e=[Q(1)]
    for x in xs:
        e=[e[0]]+[e[j]+x*e[j-1] for j in range(1,len(e))]+[x*e[-1]]
    e+=[Q(0)]*(6-len(e))
    return (e[1]-e[5])**2==4*(1+e[2]+e[4])

def ord3(xs):
    a,b,c=xs
    r,s,t=a*b,a*c,b*c
    A=r+s+t
    return (1+r)*(1+s)*(1+t)!=0 and (3+2*A+r*s+r*t+s*t)**2==4*(3+A)*(1+r)*(1+s)*(1+t)

def check():
    bank,known=read(Path(sys.argv[1]))
    extended=known.copy()
    near=set()
    for path in sys.argv[2:]:
        rows={tuple(map(Q,line.split()[1:])) for line in open(path) if line.startswith("outside ")}
        print(path,"outside",len(rows),"added",len(rows-extended))
        assert not known&rows
        extended.update(rows)
        near.update(tuple(map(Q,line.split()[1:])) for line in open(path) if line.startswith("near "))
    types=collections.Counter()
    covered=set()
    for t in extended-known:
        assert len(t)==len(set(t))==6 and all(t) and t==signature(t)
        assert all(is_square((a.numerator*b.numerator+a.denominator*b.denominator)*a.denominator*b.denominator) for a,b in choose(t,2))
        B=[x for x in choose(t,3) if len(bank.get(signature(x),()))>=4 and ord3(x)]
        if B:
            covered.update(map(signature,B))
            types['order3']+=1
        else:
            flags=tuple(sum(reg(u) for u in choose(t,l)) for l in [3,4,5])
            if not any(flags):print("irregular",line(t))
            types[flags]+=1
    print("outside",len(extended-known),"classification",types,"distinct order-three bases",len(covered))
    pairs=collections.defaultdict(set)
    for t in extended:
        for i,x in enumerate(t):
            f=t[:i]+t[i+1:]
            g=signature(f)
            pairs[g].add(x if f==g else -x)
            if f==tuple(-i for i in f[::-1]):pairs[g].add(-x)
    joined=set()
    for b,ext in pairs.items():
        for x,y in choose(ext,2):
            assert not sq(1+x*y)
            joined.add(signature(b+(x,y)))
    for t in near:
        assert len(t)==len(set(t))==7 and all(t)
        assert sum(sq(1+a*b) for a,b in choose(t,2))==20
    print("joined",len(joined),"near in graphs",len(near),"same",joined==near,"max extensions",max(map(len,pairs.values())))
    assert joined==near
if __name__=="__main__":check()
