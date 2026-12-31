"""Class numbers of the two reciprocal root fields by a compact triangular weight."""
from sage.all import ZZ,QQ,PolynomialRing,RealIntervalField,NumberField,prime_range
from ast import literal_eval
from pathlib import Path
if not __debug__:raise RuntimeError('Enable assertions')
I=RealIntervalField(120)
T=PolynomialRing(QQ,'x')
fs={f[0]:f for f in [T(literal_eval(l[13:])) for l in Path('remaining.log').read_text().splitlines() if l.startswith('monic factor ')]}
def verify(c,X):
 f=fs[c]
 assert f.degree()==24 and f.is_monic() and f.is_irreducible()
 K=NumberField(f,'t')
 nf=K.pari_nf()
 b=K.pari_bnf(proof=False)
 D=abs(K.discriminant())
 r=I(K.signature()[0])/24
 pi=I.pi()
 t=I(X).log()
 A=I.euler_constant()+(4*pi).log()+r-I(D).log()/24-(pi*pi/4+2*r*I(2).log())/t
 count=0
 cache={}
 for p in prime_range(X+1):
    for P in nf.idealprimedec(p):
        q=int(p)**int(P.pr_get_f())
        if q>X:continue
        vals,w=b.bnfisprincipal(P,1)
        assert not len(vals) and nf.idealhnf(w)==nf.idealhnf(P)
        count+=1
        if q not in cache:
            l=I(q).log()
            cache[q]=sum(l*(1-m*l/t)/(q**m+1)/6 for m in range(1,21) if q**m<X)
        A+=cache[q]
 print(c,D,K.signature(),X,count,A,flush=True)
 assert A>I('0.005')
if __name__=='__main__':
 verify(1,170000)
 verify(5,60000)
 print('PASS')
