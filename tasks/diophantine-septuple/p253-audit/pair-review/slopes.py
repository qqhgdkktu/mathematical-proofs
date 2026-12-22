"""Recompute the two height slopes using consecutive addition, dual numbers and Padé.
Usage: python3 slopes.py <directory containing rows.json and alt/>
"""
from pathlib import Path
import sys,os,json
from fractions import Fraction as Q
from math import gcd,lcm,prod
from projection import line,add,point,poly,O,red
import height_check as h

def dup(forms,z):
    return [(2 if i < 3 else 1)*sum(
        c*prod(z[j%4]**e for j,e in powers) for c,powers in forms[str(i)+'3'])
        for i in range(4)]

def valuation(t,p):
    assert t
    n=0
    while t%p==0:t//=p;n+=1
    return n

def corrections(forms,point,disc):
    initial=gcd(*dup(forms,point));out={}
    for q in range(2,1000):
        if initial%q:continue
        initial//=q**valuation(initial,q)
        d=valuation(disc,q); bound=max(2,d*d//3)
        steps=18
        m=q**(steps*d+1)
        low=Q(0);Z=point
        for j in range(1,steps+1):
            Z=[a%m for a in dup(forms,Z)]
            e=valuation(gcd(*Z,m),q)
            assert e<=d
            low+=Q(e,4**j);m//=q**e;Z=[a//q**e for a in Z]
        tail=Q(d,3*4**steps)
        assert tail*bound**2<1
        z=(low+tail/2).limit_denominator(bound)
        assert low<=z<=low+tail
        out[q]=z
    assert initial==1
    return out

def order(D,S,p):
    n=1;Z=D;f=poly(S,p)
    while Z!=O:
        Z=add(Z,D,f,p);n+=1
        assert n<5000
    return n

def run(name,idx,p):
    import two_jacobians as tj
    tj.initialize(name,idx)
    h.p=p
    S=tj.S;t=tj.X
    a,b,n=line(S,Q(0),p);c,d,m=line(S,t,p)
    inv=pow(a*d-b*c,-1,p)
    r,s=d*inv%p,-b*inv%p
    raw=json.load(open('alt/'+name+'-'+idx+'.forms'))['B']
    forms={key:[(v,[(j,int(e)) for j,e in enumerate(k) if int(e)]) for k,v in terms.items()] for key,terms in raw.items()}
    T0=point(S,0,p);T1=point(S,t,p)
    f=poly(S,p)
    ns=[n,m]+[order(add(T0,(T1[0],[s*T1[1][0]%p]),f,p),S,p) for s in [1,-1]]
    vals=[]
    for J,ord0 in zip(tj.J,ns):
        den=lcm(*(x.denominator for x in J))
        z=[int(x*den) for x in J]
        assert gcd(*z)==1
        last=h.repeated(forms,z,ord0)
        mu=corrections(forms,z,int(tj.disc))
        val=pow(ord0,-2,p)*h.scaled_log(last)-sum(red(y,p)*h.scaled_log(q) for q,y in mu.items())
        vals.append(val%p)
    assert (2*sum(vals[:2])-sum(vals[2:]))%p==0
    W=h.Dual(int(tj.U),int(tj.V))
    jet=h.repeated(forms,[h.Dual(0),h.Dual(1),W,W**2],n,True)
    local=jet.logarithmic()*pow(n,-2,p)%p
    glob=(2*r*vals[0]+s*(vals[2]-vals[0]-vals[1]))%p
    print(name,idx,p,ns,vals,'derivatives',glob,local,'residue',(glob-local)%p,flush=True)
    return (glob-local)%p

if __name__=='__main__':
    base=Path(sys.argv[1]).resolve();sys.path.insert(0,str(base));os.chdir(base)
    assert [run('S2529',idx,43) for idx in ['12356','12345']]==[20,22]
    assert [run('S1566',idx,59) for idx in ['12346','12345']]==[51,3]
