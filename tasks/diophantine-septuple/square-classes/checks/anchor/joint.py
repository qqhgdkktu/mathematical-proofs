"""Common Kummer classes on four elliptic quotients and auxiliary cubic witnesses."""
from atlas import Q,p,param,checks,atlas,square
from itertools import combinations
from math import prod
from pathlib import Path
import json,sys
def sf(t):
    t=Q(t); assert t
    return int(p.core(t.numerator*t.denominator))
def model(u,v):
    assert u*v*(u-v)
    return p.ellinit([0,str(-u-v),0,str(u*v),0])
def roots(a):
    k,r,s,linear=param(a)
    for t,(l0,l1) in linear.items():
        L=lambda b:l0+l1*b
        u,v=k*L(s)*(r-1),k*L(r)*(s-1)
        if u*v*(u-v)*L(1)!=0:yield t,u,v,L(1)
def forms(a,d):
    k,r,s,_=param(a)
    return [(Q(0),Q(1)),(1-4/k,k),(4/(k+2)-1,k+2),(Q(1),k*d[0]),(r,k*d[1]),(s,k*d[2])]
letters='bFG1rs'
def aux(a,d,lab):
    data=forms(a,d)
    q=[data[letters.index(x)] for x in lab]
    roots=[r for r,l in q]
    if len(set(roots))!=len(lab):return
    c=prod(l for r,l in q)
    if len(roots)==4:
        e=roots.pop()
        for z in roots:c*=e-z
        roots=[1/(z-e)for z in roots]
    c=sf(c)
    z,g,j=roots
    u,w=c*(g-z),c*(j-z)
    return model(u,w).ellminimalmodel()[0]
def witness(a,d):
    for n in (3,4):
        for ids in combinations(letters,n):
            lab=''.join(ids)
            if set(lab)<=set('bFG') or '1rs' in lab:continue
            E=aux(a,d,lab)
            if E is None or int(E.elltors()[0])!=4:continue
            if int(E.ellrank()[1])==0:return lab
def corpus():
    rows=atlas()
    ordered=list(dict.fromkeys(a for column in zip(*rows) for a in column))
    earlier={Q(s.split()[0]) for s in Path('witnesses.tsv').read_text().splitlines()}
    return [a for a in ordered if a not in earlier]
