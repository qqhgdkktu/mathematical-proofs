"""Coefficients in ascending order. Use in a SageMath environment."""
from sage.all import QQ, PolynomialRing
if not __debug__: raise RuntimeError("Enable assertions")
T=PolynomialRing(QQ,'x')
x=T.gen()
forms={
 9:[1,-8,-24,-56,-204,-56,-24,600,1062,232,-488,-360,-76,24,24,8,1],
 -9:[3937,3512,368,-2152,-3396,-1800,2096,3928,1894,-152,-432,-248,-132,-24,16,8,1],
 11:[7,12,96,124,71,-24,-104,-24,113,124,56,12,1],
 -11:[65,128,332,268,-145,-288,-72,168,239,160,60,12,1],
}
primes={9:5,-9:3,11:7,-11:5}
ranks={9:4,-9:4,11:4,-11:3}
groups={
 699:[(6,9)],717:[(0,11)],747:[(2,11),(5,10)],819:[(4,11)],
 866:[(1,12),(8,9)],891:[(7,10)],915:[(3,12)],939:[(6,11)],
 1005:[(0,13)],1011:[(5,12)],1035:[(2,13)]}
pairs={(i,e*j):g for g,rows in groups.items() for i,j in rows for e in ([1,-1] if i else [1])}
