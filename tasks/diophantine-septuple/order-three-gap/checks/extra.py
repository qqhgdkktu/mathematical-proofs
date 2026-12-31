"""Additional effective rational divisors. Run from checks with access to setup13, remaining and tangent."""
from setup13 import T,x
from tangent import liftV,relation,test
from sage.all import QQ,GF,matrix
from pathlib import Path
from ast import literal_eval
import remaining
src=Path(remaining.__file__).with_name('remaining.log')
def data(c):
 rows=[]
 for line in src.read_text().splitlines():
    if line.startswith('leading coefficient '):key=int(line.split()[2])
    if key!=c:continue
    if line.startswith('monic factor '):f=T(literal_eval(line.split('monic factor')[1]))
    if ' row ' in line:rows.append(literal_eval(line.split(' row ')[1]))
 assert f[0]==c and f.degree()==24 and f.is_monic() and f.is_irreducible()
 assert any(e%2 for w,e in f.change_ring(GF(3)).factor())
 return f,rows
extra={
 5:[(T([-271,622,3687,-7036,18281,-32134,32759,-4904,18347,5570,-39795,13540,-6661,-234,277])/277,
     T([289,-9993,-33830,18126,-70737,197505,15404,160036,-10225,-137495,38170,-19090,-511,831])/640,2,138)],
 1:[(x**4+6*x**2+1,-43264*x**2-7424,1,144526),
    (T([1,8,20,40,86,-40,-44,-8,1]),T([18560,150016,383616,774144,1660288,-604672,-866432,-221184]),2,125872),
    (T([-3,-48,-324,-1200,-2568,-3024,-1940,-16,3674,2224,2292,1712,816,336,100,16,1]),
     T([7,80,389,1216,2367,1360,-1211,-896,-1763,-1424,-713,-320,-99,-16,-1])/2,2,79384)]}
def check(c):
 f,rows=data(c)
 for u,v,k,d in extra[c]:
    U,V=liftV(f,u,v,k)
    assert all(z.denominator()%3 for z in U.list()+V.list())
    rel=relation(f,3,U,V,d+4)
    assert rel and rel[0]==d
    row=test(f,3,U,V,rel)
    print(c,u,'v',v,'k',k,'d',d,'row',row,flush=True)
    rows.append(row)
 A=matrix(GF(3),rows)[:,:-1]
 pivots=list(A.pivots())
 assert len(pivots)==len(rows)
 print(c,'rank',len(rows),'columns',[i+1 for i in pivots],'det',A.matrix_from_columns(pivots).det())
if __name__=='__main__':
 check(5)
 check(1)
 print('PASS')
