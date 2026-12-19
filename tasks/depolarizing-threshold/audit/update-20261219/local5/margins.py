"""Small rational inequalities for arbitrary two-qubit padding at the endpoint."""
from reserve import *
from state import evalsys,poly
if not __debug__:raise SystemExit('Assertions required')
factor=(T(2*phi(L)*a)*(2*phi(L)*a))[0,0]/(3+z*z)
slope=evalsys([q*2/3,z]+w[:-1],poly())[2]*R(2)/3/((3+z*z)*factor)
assert R('5.68')<factor and factor<R('5.70')
assert (T(col(L))*col(L))[0,0]/factor<R('1.6')
assert positive(eye(8)*R('0.8')*factor-phi(T(L)*L+L*T(L)))
assert R('1.71')<slope and slope<R('1.72')
def check5(m,k,extra):
    delta=R(1)/m
    d2=(delta/(1-delta**2/2))**2
    s=R('.00055')
    r=R('.00177')
    c=R('.902')
    n=R('3.01')
    rx=(s-n*c*(1+1/r+1/R(k))*d2)/(n*(1+d2))
    rz=R(extra)*(1-delta**2/4)/factor
    print(m,'rx',rx.str(10),'rz',rz.str(10))
    assert rx>0
    if extra:
        err=R('1.6')*(72*delta+144*delta**2)
        assert slope-err>R('1.65') and slope+err<R('1.78')
        assert rx>R('.00000263') and rz>R('.0000508')
        assert rx>(72+414720)*delta**2/40000 and rz>R(2)/40000
        assert R('1.65')/2>R('.8')
check5(2250,'.00219',0)
check5(2300,'.00204','.00029')
print('LOCAL FIVE MARGINS PASS')
