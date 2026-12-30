from joint import *
from local import code,local,candidates,coeff,support
from lift import split,places,data
def rat(x,p0):
    return code(x.numerator,p0)^code(x.denominator,p0)
def examples():
    good=Counter()
    for a in map(Q,('8','17/4','79','1047/655','25/17','11/5')):
        for p0 in (2,3,5,7,11,13,17,19,23,29,31):
            poss=local(a,p0)
            for x in range(-96,97):
                for i in (0,1,2,3,4):
                    w=Q(x,p0**i);t=w*w
                    f=[l*t+c for l,c in coeff(a)]
                    if 0 in f:continue
                    y=[rat(v,p0)for v in f]
                    if any(y[:3])or y[3]^y[4]^y[5]:continue
                    assert tuple(y[3:]) in poss
                    good['first']+=1
                    if p0==2 and t.denominator>1:good['negative t at 2']+=1
        for d in candidates(a):
            e,c=data(a,d)
            for p0 in (2,3,5,7,11,13,17,19):
                L=split(e,c,p0)
                for x in range(-56,57):
                    for i in (0,1,2,3):
                        w=Q(x,p0**i)
                        if w in e:continue
                        y=[rat(w-h,p0)for h in e]
                        if any(y[2*j]^y[2*j+1]^code(c[j],p0) for j in range(3)):continue
                        assert (y[0]^y[2],y[0]^y[4]) in L
                        good['second']+=1
                        if p0==2 and w.denominator>1:good['negative w at 2']+=1
    print(sorted(good.items()))
    assert len(good)==4 and min(good.values())>0
if __name__=='__main__':
    from collections import Counter
    a=Q(8)
    d,g=candidates(a)
    assert (d,g)==((5,-35,-7),(77,7,11))
    for label,E,expected in [('bFG',aux(a,d,'bFG'),3)]+[(tag,model(u,v).ellminimalmodel()[0],1) for tag,u,v,l in roots(a)]:
        assert list(E.ellrank()[:2])==[expected,expected]
        print(label,expected)
    for u,v in [(180,500),(-4697,500500)]:
        E=model(u,v)
        assert E.elltors()[0]==4 and E.ellrank()[1]==0
        print('roots',0,u,v,'rank 0, torsion 4')
    examples()
