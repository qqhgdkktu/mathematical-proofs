"""Exact rank-zero obstructions in any of six orientations. Sage Python with cypari2."""
from fractions import Fraction as Q
from math import isqrt, prod
from pathlib import Path
from itertools import product
from cypari2 import Pari
import sys
p=Pari()
p.allocatemem(128*1024*1024,silent=True)
def square(t):
    return t>0 and isqrt(t.numerator)**2==t.numerator and isqrt(t.denominator)**2==t.denominator
def param(a):
    assert a>0 and a not in (1,3)
    k=a*a-1
    r,s=(a-2)**2,(a+2)**2
    return k,r,s,{'J':(1,0),'bJ':(0,1),'FJ':(4-k,k),'GJ':(k-2,k+2)}
def checks(a,b):
    k,r,s,linear=param(a)
    return [c+d*b for c,d in linear.values()][1:]+[k*(b-1)*(b-r)*(b-s)]
def atlas():
    out=[]
    for line in Path('rows100000').read_text().splitlines():
        x,y,z,d,u,w,v,m=map(int,line.split())
        row=[]
        for den,left,right,rem in [(x,w,u,v),(y,v,u,w),(z,v,w,u)]:
            for sign in [1,-1]:
                a=Q(left+sign*right,den)
                b=Q(left-sign*right,den)**2
                t,F,G,J=checks(a,b)
                assert t>0 and F==Q(2*d,den)**2 and G==Q(2*rem,den)**2
                assert J>0 and square(J)==bool(m)
                row.append(a)
        assert row[0]>3 and 1<row[1]<row[0]-2
        out.append(row)
    return out
def certify(a,label):
    k,r,s,linear=param(a)
    l0,l1=linear[label]
    L=lambda b:l0+l1*b
    c=k*L(r)*L(s)
    u,v=k*L(s)*(r-1),k*L(r)*(s-1)
    assert c*u*v*(u-v)*L(1)!=0
    E=p.ellinit([0,str(-u-v),0,str(u*v),0])
    minimal=E.ellminimalmodel()[0]
    rank=minimal.ellrank()
    if int(rank[1])!=0:return None
    t=E.elltors()
    order=int(t[0])
    assert len(t[1])==2 and prod(map(int,t[1]))==order
    points=set()
    for i,j in product(range(int(t[1][0])),range(int(t[1][1]))):
        P=E.elladd(E.ellmul(t[2][0],i),E.ellmul(t[2][1],j))
        points.add(str(P))
        if len(P)==1:continue
        X=Q(str(P[0]))
        if c==l1*X:continue
        b=(c+l0*X)/(c-l1*X)
        if all(map(square,checks(a,b))):return None
    assert len(points)==order
    return order
def main():
    rows=atlas()
    ordered=list(dict.fromkeys(a for column in zip(*rows) for a in column))
    print("counts",len(ordered),len(set(r[0] for r in rows)),file=sys.stderr,flush=True)
    file=Path('witnesses.tsv')
    if sys.argv[1:]==['find']:
        with file.open('x') as out:
            for i,a in enumerate(ordered):
                for label in param(a)[3]:
                    z=certify(a,label)
                    if z:
                        print(a,label,z,file=out,sep='\t',flush=True)
                        break
                if i%50==0:print("processed",i+1,file=sys.stderr,flush=True)
    assert sys.argv[1:] in ([],['find'])
    found={}
    for line in file.read_text().splitlines():
        a,l,t=line.split()
        a=Q(a)
        assert a not in found and a in ordered
        if not sys.argv[1:]:assert certify(a,l)==int(t)
        found[a]=l
    print("distinct parameters",len(ordered),"excluded",len(found))
    for j in (1,2,4,6):
        group={r[0] for r in rows} if j==1 else {a for r in rows for a in r[:j]}
        print("first",j,"orientations:",len(group & found.keys()),"of",len(group),"parameters excluded, covering",sum(any(a in found for a in r[:j]) for r in rows),"of",len(rows),"rows")
    print("uncovered rows", [i+1 for i,r in enumerate(rows) if all(a not in found for a in r)])
if __name__=="__main__":main()
