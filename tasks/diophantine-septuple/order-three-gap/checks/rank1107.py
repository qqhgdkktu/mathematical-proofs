"""Upper bounds for the two genus-eleven Jacobians at genus 1107.

Run with setup13.py, rank.py and their dependencies on the import path.
Use the separate ideal class certificate to establish odd class number.
No unverified output of PARI bnf enters these rank bounds.
"""
from sage.all import ZZ,QQ,GF,NumberField,PolynomialRing,AA,matrix,proof
from pathlib import Path
from ast import literal_eval
import setup13
if not __debug__: raise RuntimeError("Enable assertions")
proof.all(True)
T=PolynomialRing(QQ,'x')
x=T.gen()
fns={f[0]:f for f in [T(literal_eval(l[13:])) for l in Path(setup13.__file__).with_name('remaining.log').read_text().splitlines() if l.startswith('monic factor ')]}
assert list(fns)==[5,1]
from rank import encoder
B=GF(2)
def factors(c):
 # Each pair (h,d) describes a divisor with ordinate h.  The true
 # abscissa polynomial divides f-h^2 over Q_2 and agrees with d to
 # coefficient precision N-s, verified by the factor Hensel test.
 f=fns[c]
 K=NumberField(f,'a')
 L=[]
 for a,b in cert[c]:
    h,d=T(a),T(b)
    G=f-h*h
    assert G.is_monic() and G.is_squarefree() and not G.gcd(f).degree() and d.is_monic()
    assert all(t.denominator()==1 for t in h.list()+d.list())
    D,r=G.quo_rem(d)
    precision=min(t.valuation(2) for t in r if t)
    s=max([0]+[-t.valuation(2) for t in D.inverse_mod(d) if t])
    assert precision>2*s
    vals=[d(K.gen()).valuation(v)/v.ramification_index() for v in K.primes_above(2)]
    print('factor',c,'degree',d.degree(),'N',precision,'s',s,'normalized valuations',sorted(vals))
    assert all(w+2<precision-s for w in vals)
    L.append(d)
 return L
def quart(g,h,n,er):
 # The shifted polynomial is Eisenstein, or its residual polynomial
 # for (x-1)^2/2 is Y^2+Y+1 over F_2.
 G=g(x+1)
 assert G.is_monic() and G.degree() in (2,4)
 assert all(2*b.valuation(2)+j>=G.degree() for j,b in enumerate(G) if b)
 assert G[0].valuation(2)==G.degree()//2
 if G.degree()==4: assert G[2].valuation(2)==1
 def val(a):return min([2*b.valuation(2)+j for j,b in enumerate((a%g)(x+1))if b])
 f=fns[5]
 assert val(f)==2*val(h)==n and val(f-h*h)==er>n+4
def basis(c,p):
 f=fns[c]
 if p==3:
    assert c==5
    L=[T(3),T(-1)]
    for g in [x*x+1,x**3-x*x+1,x**3+x*x-x+1]:
        r=g.change_ring(GF(3))
        assert r.is_irreducible()
        a=f.change_ring(GF(3))%r
        assert pow(a,(3**g.degree()-1)//2,r)==1
        L.append(g)
    return L
 if c==1:
    L=[T(-1),T(2)]
    for a in (0,1,-1,3):
        assert f(a) and f(a).is_padic_square(2)
        L.append(x-a)
    return L
 assert c==5
 assert f(QQ(1)/2).is_padic_square(2)
 L=[T(-1),T(2),T(5),x-QQ(1)/2]
 for g in [x**2+1,x**2-4*x-3]:
    a=f%g
    if g==x*x+1:assert a==64**2
    else:quart(g,(x-1)**12,24,29)
    L.append(g)
 z=x-1
 g=z**4-2*z**2-4*z-4
 quart(g,z**14+z**12,24,29)
 L.append(g)
 return L

# Coefficients in ascending order.
cert={1: [([-512, 1536, -1536, 512],
      [714781356085745,
       272337616309248,
       712667263124180,
       363700544336560,
       712994930070982,
       820294284473632,
       25676388068276,
       248414863111728,
       1]),
     ([-512, 1536, -1536, 512],
      [1057136735063969,
       186669632051456,
       989337580548964,
       1026348166236752,
       6065268876182,
       250204294025376,
       632760256273444,
       824647601668752,
       1]),
     ([64, -384, 960, -1280, 960, -384, 64],
      [214690278561153,
       26390086504208,
       442911257962932,
       822948233479008,
       386053402635158,
       569522299075024,
       89079835981556,
       673552253542336,
       1]),
     ([64, -384, 960, -1280, 960, -384, 64],
      [499790798177361,
       283208736828384,
       134625600804884,
       639042463444816,
       358897412282726,
       402151726818368,
       309511255570804,
       510578878672656,
       1]),
     ([128, -768, 1920, -2560, 1920, -768, 128],
      [311127820314769,
       352835535610568,
       408347342365732,
       196981682640648,
       657468460020038,
       333013507692952,
       253132011170372,
       1082194404163224,
       1]),
     ([-8, 72, -288, 672, -1008, 1008, -672, 288, -72, 8],
      [778750112731225,
       437993377494512,
       852841042264844,
       23817838506960,
       171750513480830,
       2506193705936,
       709989752437404,
       311674119254832,
       1])],
 5: [([512],
      [991724826951885,
       1076951876699720,
       187256883999528,
       713720751179624,
       521846158414474,
       1068456769690232,
       803762711656352,
       1105192736132824,
       1]),
     ([1024],
      [445902785175861,
       1095650836853120,
       1095462942297280,
       481246465515008,
       607738621895618,
       629445580605536,
       209972360690472,
       370410563451680,
       1]),
     ([-256, 256],
      [146951880750553,
       949635546538712,
       843489444637036,
       752664842769536,
       1118300505700478,
       1117360201645240,
       807293508322780,
       299979925595888,
       1]),
     ([-512, 512],
      [724361090649157,
       113433617201408,
       831537250243472,
       1057077970786848,
       627386414448114,
       254651761894496,
       1029146699720344,
       470299455553792,
       1]),
     ([128, -256, 128],
      [635485024772389,
       312211257904088,
       1112184698451592,
       644150742116376,
       127891233370274,
       220280612668680,
       454715139138896,
       239249623281864,
       1]),
     ([256, -512, 256],
      [630099878501229,
       26560427999456,
       11202859553992,
       835940179394720,
       960851698763146,
       163004695909056,
       369611623461536,
       309223714220864,
       1])]}

def final1():
    f=fns[1]
    g=x**8-12*x**7+14*x**6+12*x**5-14*x**4-8*x**3+24*x**2-64*x-12
    # All roots pi have value one for v(2)=4. The residue of pi^4/2
    # satisfies Y^2+Y+1=0 so degree eight is forced and weights suffice.
    assert g[0].valuation(2)==2 and g[4].valuation(2)==1
    assert all(4*a.valuation(2)+j>=8 for j,a in enumerate(g) if a)
    a=1+2*x.inverse_mod(g)
    q=x**4/2
    h=x**46*(1+q+q*x+q*x**2+(1+q)*x**3+x**4)
    def val(h):
        return min(4*t.valuation(2)+j for j,t in enumerate(h%g)if t)
    assert val(f(a))==2*val(h)==92 and val(f(a)-h*h)==101
    d=T(a(T.quotient(g,'w').gen()).charpoly('x'))
    assert d.degree()==8 and d.is_squarefree() and not d(a)%g
    print('final1',d)
    return d

def final5():
    f=fns[5]
    g=x**8-4*x**7-2*x**6-16*x**4-8*x**3+12*x**2+8*x+10
    a=1+x**5
    h=x**72*(1+x**3+x**4+x**5)
    def val(h):
        return min(8*t.valuation(2)+j for j,t in enumerate(h%g)if t)
    assert g[0].valuation(2)==1 and all(r.valuation(2)>0 for r in g.list()[:-1])
    assert val(f(a))==2*val(h)==144 and val(f(a)-h*h)==161
    d=T(a(T.quotient(g,'w').gen()).charpoly('x'))
    assert d.degree()==8 and d.is_squarefree() and not d(a)%g
    print('final5',d)
    return d

def verify(c):
 f=fns[c]
 assert f.degree()==24 and f.is_irreducible() and f.is_monic()
 primes=[3,2]if c==5 else [2]
 K=NumberField(f,'a')
 disc=ZZ(f.discriminant()).factor(proof=True)
 assert all(p in primes or e==1 for p,e in disc)
 print(c,'signature',K.signature(),'disc',disc)
 S=sum([K.primes_above(p)for p in primes],[])
 # Candidates only. Verify support, dimension, and independence explicitly.
 U=list(K.S_unit_group(S=S,proof=False).gens_values())
 assert len(U)==sum(K.signature())+len(S)
 for u in U:
    I=K.ideal(1)
    for v in S:I*=v**u.valuation(v)
    assert I==K.ideal(u)
 emb=sorted(K.embeddings(AA),key=lambda s:s(K.gen()))
 def cond(a):
    n=a.norm()
    sig=[int(u(a)<0) for u in emb]
    return [int(n<0)]+[n.valuation(p) for p in primes]+[a+b for a,b in zip(sig[::2],sig[1::2])]
 A=matrix(B,[cond(u) for u in U])
 print('units',len(U),'initial rank',A.rank())
 for p in primes:
    V=K.primes_above(p)
    deg=sorted(v.ramification_index()*v.residue_class_degree() for v in V)
    assert deg=={(5,2):[8,16],(5,3):[2,3,4,7,8],(1,2):[24]}[c,p]
    enc=encoder(K,V,p)
    L=basis(c,p)
    if p==2:L+=factors(c)
    if p==2:L.append(final1() if c==1 else final5())
    M=matrix(B,[enc(d(K.gen())) for d in L])
    G=matrix(B,[enc(u)for u in U])
    target=len(V)+(12 if p==2 else 0)
    assert M.rank()==len(L)==target
    if p==2:assert A.augment(G).rank()==len(U)
    A=A.augment(G*M.right_kernel_matrix().transpose())
    print('p',p,'degrees',deg,'local independent',M.rank(),'of',target,'constraints rank',A.rank())

 b=len(U)-A.rank()-len(primes)
 print('rank at most under odd class number',b)
 assert b=={5:5,1:7}[c]
if __name__=='__main__':
 for c in (5,1):verify(c)
 print('PASS')
