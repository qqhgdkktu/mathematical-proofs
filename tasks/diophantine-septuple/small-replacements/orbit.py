"""Generate bounds on the number of replaceable positions. Python 3.10+."""
from enumerate_bases import canonical, order_three, H, Q, sq, combinations, prod, isqrt, gcd
from collections import Counter
import csv, subprocess, sys
from pathlib import Path

def read():
    A=[tuple(map(Q,l.split())) for l in Path('bases.txt').read_text().splitlines()]
    assert len(A)==len(set(A))==355
    for T in A:
        assert canonical(T)==T and len(set(T))==3 and all(T) and order_three(T)
        assert sorted(map(H,T))[1]<=2000
    return A

def candidates(A,program):
    rows=''.join(str(i)+' '+' '.join(str(v) for t in T for v in t.as_integer_ratio())+'\n'
                 for i,T in enumerate(A,1))
    out=subprocess.run([str(Path(program).resolve())],input=rows,text=True,capture_output=True,check=True)
    table=[set() for T in A]
    for r in out.stdout.splitlines():
        i,n,d=map(int,r.split())
        assert 1<=i<=len(A) and 0<abs(n)<=min(map(H,A[i-1])) and 1<=d<=min(map(H,A[i-1])) and gcd(n,d)==1
        w=Q(n,d)
        if w not in A[i-1]:table[i-1].add(w)
    return table

def red(x,p):return x.numerator*pow(x.denominator,-1,p)%p

def primes(N):
    return [p for p in range(5,N+1,2) if all(p%d for d in range(2,isqrt(p)+1))]

def triples(T,p):
    if any(t.numerator*t.denominator%p==0 for t in T):return None
    a,b,c=A=tuple(red(t,p) for t in T)
    k=a*b*c%p
    L=[a*b%p,a*c%p,b*c%p]
    if len(set(L))<3 or p-1 in L:return None
    roots={i*i%p:i for i in range(p)}
    yS=roots[prod(1+x for x in L)%p]
    inv=pow(k,-1,p)
    ans=[]
    for t in range(p):
        x=k*t%p
        if x==1 or not all((1+h*t)%p in roots for h in A):continue
        y=roots[prod(x+d for d in L)%p]
        offsets=[((yS+s*y)**2*pow(1-x,-2,p)-sum(L)-1-x)*inv%p for s in (-1,1)]
        ans.append((t,*offsets))
    if all((1+h*inv)%p in roots for h in A):
        ans.append((None,inv,inv))
    return ans

def localmax(T,w,p):
    """Treat the pole as passing whenever consistent with the unit a."""
    if w.numerator*w.denominator%p==0:return None
    pts=triples(T,p)
    if pts is None:return None
    q=red(w,p)
    squares={x*x%p for x in range(p)}
    def ok(t):
        return (red(T[0],p)*q if t is None else 1+q*t)%p in squares
    return max(sum(map(ok,B)) for B in pts)

def classify(T,W):
    fixed=set()
    moving=0
    common=[]
    witnesses=[]
    for w in sorted(W):
        miss=[i for i,t in enumerate(T,1) if not sq(1+t*w)]
        assert len(miss)<=1
        p2=p3=0
        for p in primes(499):
            m=localmax(T,w,p)
            if m is None:continue
            if m<3:p3=p3 or p
            if m<2:p2=p;break
            if p3 and miss:break
        if miss:
            if not p3:fixed.update(miss)
        elif not p3:
            common.append(w)
        elif not p2:
            moving+=1
        witnesses.append((w,miss[0] if miss else 0,p2,p3))
    return (6 if common else len(fixed)+min(3,moving)),witnesses,common

def run(program):
    A=read()
    C=candidates(A,program)
    counts, raw = Counter(), Counter()
    with open('bounds.csv','w',newline='') as f,open('witnesses.csv','w',newline='') as g:
        tab=csv.writer(f,lineterminator='\n')
        wit=csv.writer(g,lineterminator='\n')
        tab.writerow(['row','a','b','c','H','initial','bound'])
        wit.writerow(['row','candidate','miss','p_below_two','p_below_three'])
        for i,(T,W) in enumerate(zip(A,C),1):
            bound,details,common=classify(T,W)
            tab.writerow([i,*T,min(map(H,T)),len(W),bound])
            for w in details:wit.writerow([i,*w])
            counts[bound]+=1
            r=6 if any(not m for w,m,p,q in details) else len(set(m for w,m,p,q in details))
            raw[r]+=1
            if bound>=2:
                left=[str(w) for w,m,p,q in details if not(q if m else p)]
                print(i,bound,*T,'survive',*left,'all-six',*[str(x) for x in common])
    print('bases',len(A),'all three bounded',sum(max(map(H,T))<=2000 for T in A))
    print('largest height',max(max(map(H,T)) for T in A))
    print('base-candidate pairs',sum(map(len,C)))
    print('before reduction',sorted(raw.items()))
    print('orbit bounds',sorted(counts.items()))
    assert counts=={0:239,1:107,2:8,6:1}

if __name__=='__main__':
    assert __debug__
    run(sys.argv[1])
