"""Necessary ranks at genus 1035. This test does not require class groups."""
from curves import T,x
from tangent import liftV,relation,test
from sage.all import GF,matrix
from ast import literal_eval
from pathlib import Path
lines=Path(__file__).with_name('joint.log').read_text().splitlines()
rows=[literal_eval(l[len('required square 1 '):]) for l in lines if l.startswith('required square 1 ')]
F=GF(3)
for c,k,a,b,s,t in [(65,4,16,208,16,32),(4001,8,32,32,64,160)]:
    f,=[T(row) for row in rows if row[0]==c]
    assert f.degree()==24 and f.is_monic() and f.is_irreducible()
    red=f.change_ring(F)
    assert not red.is_square()
    print('constant',c,'discriminant divisible by 3',not bool(f.discriminant()%3),
          'mod 3 factors (degree, multiplicity)',sorted((h.degree(),e) for h,e in red.factor()))
    mat=[]
    for u,v,r in [(T(1),T(0),1),(x+2,T(1),k),(x+1,T(a),k),(x-1,T(b),k),(x*x+2*x-1,s*x+t,k)]:
        U,V=liftV(f,u,v,r)
        assert all(z.denominator()%3 for z in U.list()+V.list())
        rel=relation(f,3,U,V,75000)
        assert rel
        row=test(f,3,U,V,rel)
        mat.append(row)
        print(u,v,'power',r,'d',rel[0],'c',rel[-1],'row',row,flush=True)
    assert matrix(F,mat)[:,:-1].rank()==5
    print('rank at least 5 and at least 6 if there is a finite point with 3 dividing the denominator')
print('PASS')
