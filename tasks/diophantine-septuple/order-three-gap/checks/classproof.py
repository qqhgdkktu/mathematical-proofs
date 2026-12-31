"""Small principal ideals for an unconditional explicit-formula bound."""
from sage.all import ZZ,RealIntervalField,NumberField,prime_range
from setup13 import get
I=RealIntervalField(120)
assert I.euler_constant()>I('0.57721566')
assert I(3).zeta()*7/2<I('4.208') and I.pi()**2/3<I('3.290')
def verify(c,X,t):
 K=NumberField(get(c),'t')
 nf=K.pari_nf()
 # Candidate generator oracle only. No class number or regulator from bnf is used.
 b=K.pari_bnf(proof=False)
 D=abs(K.discriminant())
 r=I(K.signature()[0])/24
 pi=I.pi()
 A=I('0.57721566')+(4*pi).log()+r-I(D).log()/24-(I('4.208')+r*I('3.290'))/(t*t)-pi.sqrt()*t/24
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
            cache[q]=sum(l*(-(m*l/t)**2).exp()/(q**m+1)/6 for m in range(1,11))
        A+=cache[q]
 print(c,D,K.signature(),X,t,count,A,flush=True)
 assert A>I('0.01')
if __name__=='__main__':
 assert __debug__
 verify(65,95000,11)
 verify(4001,18000,10)
 print('PASS')
