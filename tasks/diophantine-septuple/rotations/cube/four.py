"""Close the interval (2,600,000,4,000,000]. See §§8–9 in ../proof.md."""
import parity as src
from parity import *
for key,pairs in json.loads((w/'support4.json').read_text()).items():
 d=int(key)
 V=[tuple(map(Q,X))for X in pairs]
 assert d not in witness or witness[d]==V
 witness[d]=V
 assert index(d)>=4

def sign(a):return (a>0)-(a<0)
patterns=sorted(set(tuple(map(sign,(x,y,z,x+y,x+z,y+z,x+y+z))) for x,y,z in product(range(-6,7),repeat=3)))
assert len(patterns)==99
@cache
def signed(q,T):
 if not possible(q,T):return False
 A=[{1 if k==0 else -1 if k==q else 0 for k in s}for s in T]
 for ptn in patterns:
    if not all(a in b for a,b in zip(ptn,A)):continue
    V=tuple(t.difference((0,q)) if s==0 else frozenset([0 if s==1 else q]) for s,t in zip(ptn,T))
    if possible(q,V):return True
 return False

def obstruction():
 d=91417;p=113
 assert d==113*809 and all(pow(t,56,p)==1 for t in [-1,2,809])
 for k,a,b,c,h,e,f in [(113,11,27,4,0,0,0),(809,3,7,8,4,179,13),(d,5,1511,48,0,1,1)]:
    l=d//k
    assert k*a*a-b*b==l*c*c and gcd(a,b,c)==1
    if k!=113:assert k*h*h+l*f*f==e*e and gcd(h,e,f)==1
    # Normalize W or X mod 113. The unused term has coefficient 0 mod 113.
    X,W=(0,1) if k%p==0 else (1,0)
    T=field(p);eps=set()
    for Y in T[(k*X*X-l*W*W)%p]:
       for Z in T[(k*X*X+l*W*W)%p]:
          U={i%p for i in [k*a*X+s*b*Y-l*c*W for s in (1,-1)] if i%p}
          V={i%p for i in [(Z+s*Y if k==113 else k*h*X+s*e*Z+l*f*W) for s in (1,-1)] if i%p}
          assert U and V and all(u*v%p not in T for u in U for v in V)
          eps.update((int(u in T),int(v in T)) for u in U for v in V)
    print('Kummer class (1,k) excluded',k,'Legendre square bits',sorted(eps))
 A=(Q('17696332161/67600'),Q('2205893726550591/17576000'))
 B=(Q('51182331783765625/319944769'),Q('11579239338229390641177000/5722852083103'))
 for (x,y),a,b in [(A,809,809),(B,1,2)]:
    assert x*(x*x-d*d)==y*y
    square(x/a);square((x-d)/b)
 p=17;a=-d*d%p;T=field(p)
 assert 1+sum(len(T.get(x*(x*x+a)%p,()))for x in range(p))==16
 assert all(mul((x,y),4,a,p) is None for x in range(p)for y in T.get(x*(x*x+a)%p,()))
 assert point(B,p)==(9,0) and mul(point(A,p),2,a,p)==(8,0)
 assert add((9,0),(8,0),a,p)==(0,0)
 assert direct(d,p)[11]=={1} and d%p==8
 print('forced x=8 at 17, projected x in {0,9}')

qs={2600671:[257],2943409:[17],3044551:[17,23,29],3120263:[17],
    3196823:[41,127],3279713:[31],3282337:[31],3715303:[7,13],
    3852247:[17],3994193:[17]}
done=0;planes=0;special=0
for l in open(w/'four.log'):
 if not l.startswith('live'):continue
 planes+=1
 row=ast.literal_eval(l[l.index('('):l.index(')')+1]);v=ast.literal_eval(l[l.index('['):])
 for h,t in v:
    D=tuple(row[i-1]for i in h);I=tuple(t[i-1]for i in h)
    if max(D)==3748097:
       assert D==(63911,2620351,91417,41,8927,366007,3748097) and I==(1,0,11,0,0,0,10)
       obstruction();special+=1
    else:
       P=qs[max(D)]
       assert test(D,I,2,P,signed)
       print('excluded',D,I,'by',P)
    done+=1
assert planes==11 and special==1 and done==19
print('CLOSED',planes,'planes,',done,'orientations, positive controls',src.controls)
