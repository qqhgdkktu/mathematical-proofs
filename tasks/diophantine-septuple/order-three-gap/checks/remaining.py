"""Reciprocal splitting, denominator conditions and ranks forced at genus 1107."""
from sage.all import ZZ,GF,matrix,prime_range,prod
from setup13 import T,x
from ast import literal_eval
from pathlib import Path
from tangent import liftV,relation,test
def read():
    q=[]
    for line in Path('extend.log').read_text().splitlines():
        if line.startswith("degree 24 "):
            f=T(literal_eval(line[10:]))
        if line.startswith("forced "):
            exc=literal_eval(line[line.index('['):])
            pp=[p for p in prime_range(3,10001) if p not in exc]
            assert len(pp)==int(line.split()[1]) and len(str(prod(pp)))==int(line.split()[3])
            assert 3 in pp
            q.append((f,pp))
    assert len(q)==2
    return q
def check(f,ps):
    a=f.leading_coefficient()
    assert a in (1,5)
    z=T.fraction_field().gen()
    g=(f((z+1/z)/2)*(2*z)**24).numerator()
    fs=sorted([h*h.denominator()for h,e in g.factor()],key=lambda h:(h.leading_coefficient(),-h[23]))
    h,r=fs
    assert h.is_monic() and h.degree()==24 and h[0]==a and h[23]==8
    assert r==h.reverse(24) and g==h*r and h.is_irreducible()
    res=abs(ZZ(h.resultant(r)))
    assert res==(2**450*3**8 if a==5 else 2**572)
    print('leading coefficient',a,'reciprocal pair, resultant',res.factor())
    print('monic factor',list(h))
    # In homogeneous coordinates of opposite parity only the leading
    # or the constant term survives mod 8.
    for u in range(8):
        for v in range(8):
            if (u+v)%2:
                val=sum(h[j]*u**j*v**(24-j) for j in range(25))
                assert (val-(a if u%2==0 else 1))%8==0
    if a==5:
        pp=[p for p in ps if p%5 in [2,3]]
        print('forced into the parameter denominator',len(pp),'digits',len(str(prod(pp))))
        div=[(x*x+1,T(64),4)]
    else:
        div=[(x,T(1),1),(x+1,T(512),2),(x-1,T(512),1)]
    F=GF(3)
    assert any(e%2 for w,e in h.change_ring(F).factor())
    m=[]
    for u,v,k in [(T(1),T(0),1)]+div:
        U,V=liftV(h,u,v,k)
        assert all(y.denominator()%3 for y in U.list()+V.list())
        rel=relation(h,3,U,V,415000)
        assert rel
        row=test(h,3,U,V,rel)
        print(u,v,'k',k,'d',rel[0],'row',row,flush=True)
        m.append(row)
    A=matrix(F,m)[:,:-1]
    pivots=list(A.pivots())
    assert len(pivots)==len(m)
    print('rank',len(m),'columns',[i+1 for i in pivots],'det',A.matrix_from_columns(pivots).det())
if __name__=='__main__':
    data=read()
    assert [f.leading_coefficient() for f,pp in data]==[5,1]
    for f,pp in data:check(f,pp)
    print("PASS")
