"""Implications of the three exact finite tests and previously proved lemmas.
All thresholds here use rational arithmetic. No floating point input.
"""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Enable assertions")
q=F('0.22139222157712458061741315580171')
t=1-4*q/3
tlo=1-4*(q+F(1,10**32))/3
assert int(t*2**40)==int(tlo*2**40)==774947198545
h=2*q/3;hhi=2*(q+F(1,10**32))/3;k=1-h
assert t<F('.705') and t*t<F('.49676') and tlo*tlo>F('.4967')
M={3:F('1.24'),4:F('1.056'),5:F('.901')}
for n in (3,4,5):assert 2*k**n<M[n]
delta=F(1,2**11)
assert 63*(F(2*2**36,2**64)+F(1,2**30))<F(1,2**18)
assert delta/(16*F('1.01'))>F('.00003')
assert delta/(16*F('1.01')*F('.01'))>F('.003')
def sine(d,s):
    assert 0<d<1 and 0<s<1 and d*d*(1-d*d/4)>(s+F('3e-12'))**2
sine(F('.00065'),F('.000649'))
assert F('.003')*F('.01')**2>F('2.4e-10')
assert F('.00075')*F('.99')/F('1.0001')>F('.00074')
assert F('.003')*F('.00074')/F('.00374')*F('.000649')**2-F('.00075e-8')>F('2.4e-10')
z=F('.09639629766787')-F('2e-12')
assert (1+z*z)/(3+z*z)>F('.578')**2
assert F('.005')/(1-F('.0000165'))<F('.071')**2
sine(F('.507'),F('.48'))
assert F('.00075')*(F('.38')**2-F('1e-8'))/F('1.01')>F('.00003')
assert F('.23')/(1-F('5.5e-7'))<F('.48')**2
sine(F('.098'),F('.08'))
assert F('.003')*F('.04')**2>F('9e-7')
assert F('.00075')*F('.84')*(F('.04')**2-F('1e-8'))/F('1.01')>F('9e-7')
print('PASS triple bounds 2.4e-10, 3e-5, 9e-7')
# Complementary operator gap for one plus m.
gamma=F('.00648')
assert 1-2*t**2>gamma
k0=(3/h+1/(h+2*tlo))/2
Y={3:F('.00011'),4:F('9.4e-6')}
for n,d0 in [(3,F('.05')),(4,F('.02'))]:
    assert (4/k0)**n>d0
    g=gamma+2*(tlo**2-hhi)*d0
    assert 1/(2**n/gamma+1/(g*h**n))>Y[n]
    assert 2*h*k*h**n/(hhi*hhi+k*k)>Y[n] and h**n>Y[n]
assert (4/k0)**2>gamma and 2*h**5*gamma>F('9e-7')
print("PASS operator complement, one plus three, one plus four, two plus three")

# Weighted complement. In the shifted pair test the triple majorant acts
# on the entire triple input. Its scalar component has F(x)c = x c.
alpha={1:F('.1475'),2:F('.0016')}
assert h>alpha[1] and h*h>alpha[2]
assert (4/k0)**2*h*h>alpha[2]
assert 2*alpha[2]*h**3>F('1.02e-5')
# Variance bound diag(p)-pp^T, and the off-diagonal bound by purity
V={3:F('.917'),4:F('.793')}
for m in (3,4):
    assert V[m]/2>=F(1,4) and V[m]**2>2*((1+t*t)/2)**m
print('PASS shifted pair implication and variance bounds')
target=F('1.69e-19')
def separate(m,v):
    # sqrt((1-v)*m)-sqrt(v*V4)>sqrt(target) without taking roots
    A=(1-v)*m;B=v*V[4]
    assert A-B-target>0 and (A-B-target)**2>4*B*target
def first(g,v):
    separate(1/(2/g+1/Y[3]),v)
separate(F('.00076'),F('.00095'))
first(F('3e-5'),F('.0000165'))
first(F('9e-7'),F('5.5e-7'))
assert F('.30')/(1-F('1e-8'))<F('.548')**2
sine(F('.030'),F('.0299'))
assert F('.003')*F('.00070')/F('.00370')*F('.0299')**2-F('7.5e-12')>F('5e-7')
first(F('5e-7'),F('1e-8'))
first(F('2.4e-10'),F('1.5e-10'))
for lo,lo2 in [('.0000165','.00089'),('.00006','.000475'),('5.5e-7','.005'),('1e-8','.23'),('1.5e-10','.30')]:
    p=F(lo)*F(lo2)**2
    assert F('1.3e-8')*p>target
# D^2=2p/(1+sqrt(1-p))<=1.1 p
p=F('1.5e-10')
assert F('.9')**2<1-p and F(2)/F('1.9')<F('1.1')
assert (F('.000666')-F('.00065'))**2>F('1.1')*p
assert F('.00089')+F('.00006')==F('.00095')==2*F('.000475')
print('PASS four-site bound',target)
# Every complex two-plane has a zero of a holomorphic quartic.
assert 2*z/(3+z*z)>F('.064')
sine(F('.032'),F('.0319'))
assert F('.003')*F('.024')**2>F('5.7e-7')
assert F('.00075')*(1-100*F('.024')**2)/(1+F('.024')**2)>F('.00070')
assert F('.003')*F('.00070')/F('.00370')*F('.0319')**2-F('7.5e-12')>F('5.7e-7')
assert F('5.7e-7')/(4*M[5])>F('1.58e-7')

assert F('1.58e-7')*F('6.1e-7')**2>F('5.87e-20')
assert F('3.721e-13')/F('.75')<F('4.97e-13')
print('PASS mixed triple and stationary operator bounds')

# Outward square roots using exact integer arithmetic.
from math import isqrt
def sqrt_up(u):
    assert u>0
    S=10**30
    r=F(1+isqrt((S*S*u.numerator)//u.denominator),S)
    assert (r-F(1,S))**2<=u<r*r
    return r
def reserve(b,r):
    n=5-b
    g=target if n==4 else F('2.4e-10')
    y=Y[4] if n==4 else F('1.02e-5')
    assert 0<r<1
    assert 2*r+(F('.000666') if n==4 else F('.00065'))<F(1,1500)
    L=1-r*r
    U=1-2*M[5]*r/y
    B=F('.705')*r*(sqrt_up(2*V[n]/(alpha[b]*g))+sqrt_up(2*V[n]/y))
    B+=2*M[5]*r*r*sqrt_up(1/(g*y))
    assert U>0
    print('cut',b,n,'radius',r,'tail',r*r,'determinant reserve',float(L*U-B*B))
    return L*U-B*B
if __name__=='__main__':
    assert F('1.77e-10')**2==F('3.1329e-20')
    assert F('6.1e-7')**2==F('3.721e-13')
    assert reserve(1,F('1.77e-10'))>F('.0092')
    assert reserve(2,F('6.1e-7'))>F('.0085')
    assert reserve(1,F('1.78e-10'))<0 and reserve(2,F('6.2e-7'))<0
    print('PASS common radius 1.77e-10 with negative controls on the chosen lower estimate')
