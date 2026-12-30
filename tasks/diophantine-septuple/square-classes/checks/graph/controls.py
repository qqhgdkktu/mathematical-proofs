"""Finite exact controls and mixed sums. No external dependencies."""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations as choose, product
from collections import Counter
import csv, sys, hashlib, lzma
from pathlib import Path
from olive import entries

def root(v):
    if v>=0 and (s:=isqrt(v.numerator*v.denominator))**2==v.numerator*v.denominator:
        return Q(s,v.denominator)
def adj(x,y):return root(1+x*y) is not None
def canon(row):
    return min(tuple(sorted(row)), tuple(sorted(-x for x in row)))
def bad(row):
    assert len(set(row))==len(row) and 0 not in row
    return [(f,g) for f,g in choose(row,2) if not adj(f,g)]
def curve(A,B,C):
    def add(P,R):
        if P is None:return R
        if R is None:return P
        t,y=P
        u,w=R
        if t==u and y==-w:return None
        m=(y-w)/(t-u) if t!=u else (3*A*t*t+2*B*t+C)/(2*y)
        v=(m*m-B)/A-t-u
        return v,m*(t-v)-y
    return add
def sums(T,f,g,hs):
    a,b,c=T
    add=curve(a*b*c,a*b+b*c+a*c,a+b+c)
    def pt(x,s):
        y=root((1+a*x)*(1+b*x)*(1+c*x))
        assert y is not None
        return x,s*y
    for i,j in product((-1,1),repeat=2):
        P=add(pt(f,1),pt(g,i))
        for h in hs:
            if f==g and i<0:continue
            R=add(P,pt(h,j))
            if R is not None:
                v,y=R
                assert y*y==(1+a*v)*(1+b*v)*(1+c*v)
                yield v
            else:yield None

generated=set()
def analyze(rows,bank):
    scores=Counter()
    census=Counter()
    gains=set()
    for tag,row in rows.items():
        [(f,g)]=bad(row)
        core=[a for a in row if a not in (f,g)]
        if tag in ('AS-001','AS-100'): print(tag,'bad',str(f),str(g))
        census[sum(canon(core+[p]) in bank for p in (f,g))]+=1
        for T in choose(core,3):
            extras=[a for a in core if a not in T]
            points=[Q(0)]+extras+[f,g]
            triples=list(choose(points,3))+[(i,i,j) for i in points for j in points]
            for v in (w for a,b,c in triples for w in sums(T,a,b,[c])):
                if v in (None,0) or v in row:
                    scores['degenerate']+=2
                    continue
                assert all(adj(t,v) for t in T)
                generated.add(abs(v))
                for p in (f,g):
                    n=18+sum(adj(t,v) for t in extras+[p])
                    scores[n]+=1
                    if n>=20:
                        candidate=canon(core+[p,v])
                        assert len(bad(candidate))==21-n
                        gains.add(candidate)
                        print("transition",tag, labels.get(candidate,"outside"),str(v))
    assert sum(scores.values())==1800*len(rows)
    print('rows',len(rows),'count of retained halves in optional census',census if bank else 'n/a')
    print('scores',scores,'distinct successes',len(gains))
    for c in sorted(gains):print('successful row',*map(str,c))

if __name__=='__main__':
    bank=set()
    if len(sys.argv)>1:
        file=Path(sys.argv[1])
        print('optional sextuple control enabled')
        data=lzma.decompress(file.read_bytes()) if file.suffix=='.xz' else file.read_bytes()
        print('input sextuples CSV hash',hashlib.sha256(data).hexdigest())
        for r in csv.DictReader(data.decode().splitlines()):
            row=list(map(Q,r['entries'].split()))
            assert len(row)==6 and bad(row)==[]
            bank.add(canon(row))
        print('distinct input sextuples up to global sign',len(bank))
    T=list(map(Q,'3276/2255 14432/14625 -80993/266500'.split()))
    assert Q('1089759500/480464127') in set(sums(T,Q(0),Q(0),[Q('-171988/263835')]))
    print('N5 control recovered')
    rows={}
    for line in Path('samples.tsv').read_text().splitlines():
        t,*r=line.split()
        assert len(r)==7 and t not in rows
        rows[t]=list(map(Q,r))
    assert canon(rows['AS-001'])==canon(list(map(Q,'243/560 1147/5040 1100/63 7820/567 95/112 38269/6480 196/45'.split())))
    assert rows['AS-100']==list(map(Q,'-680504/16215 -284625/13912 -71490549/11891000 -218456/140415 -11830464/8597875 -123950750/414630177 399119/17929560'.split()))
    seen=set(map(canon,rows.values()))
    labels={canon(v):t for t,v in rows.items()}
    print('distinct starting 7-sets',len(seen))
    analyze(rows,bank)
    G=(Q(-1),Q(10))
    P=None
    add=curve(Q(1),Q(0),Q(-23))
    extra={}
    for i in range(1,14):
        P=add(P,G)
        if i<4:continue
        X,Y=P
        k=(2*X+46-4*Y)/(4*X+7)
        row,f=entries(k)
        assert f==(k*k-k+2-2*X)**2
        if canon(row) not in seen:
            seen.add(canon(row))
            extra[i]=row
    print('olive multiples outside sample',list(extra))
    analyze(extra,bank)
    if bank:
        from graph import scan
        scan(rows,extra,bank,generated)
