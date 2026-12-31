"""Known directions on the two Jacobians. Use with the previous tangent module."""
from setup13 import T,x,get
from tangent import liftV,relation,test
from sage.all import GF,matrix
def check(c):
    F=GF(3)
    f=get(c)
    assert f.is_monic() and f.degree()==24 and f.is_irreducible()
    red=f.change_ring(F)
    assert any(e%2 for h,e in red.factor())
    k,a,b,s,t={65:(4,16,208,16,32),4001:(8,32,32,64,160)}[c]
    data=[(T(1),T(0),1),(x+2,T(1),k),(x+1,T(a),k),(x-1,T(b),k),(x*x+2*x-1,s*x+t,k)]
    if c==65:
        data.extend([(x**4-4*x*x-1,-18176*x**3-37408*x*x-4288*x-8832,4),
                     (x**4+4*x**3+4*x*x+1,-16*x*x-32*x,4)])
    else:data.append((x**4+4*x**3+4*x*x+4*x+7,-192*x*x-1024*x-1216,8))
    m=[]
    for u,v,r in data:
        U,V=liftV(f,u,v,r)
        assert all(y.denominator()%3 for y in U.list()+V.list())
        rel=relation(f,3,U,V,75000)
        assert rel
        row=test(f,3,U,V,rel)
        print(c,u,v,r,'d',rel[0],'c',rel[-1],'row',row,flush=True)
        m.append(row)
    A=matrix(F,m)[:,:-1]
    pivots=list(A.pivots())
    assert len(pivots)==len(m)==(7 if c==65 else 6)
    d=A.matrix_from_columns(pivots).det()
    assert d
    print(c,'rank',len(m),'columns',[i+1 for i in pivots],'det',d,flush=True)
if __name__=='__main__':
    check(65)
    check(4001)
    print("PASS")
