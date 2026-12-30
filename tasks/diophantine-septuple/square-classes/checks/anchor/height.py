from lift import lift,test,gcd
from scan_local import *
def ordered(a):
    assert a>3
    return [d for d in filter_local(a,candidates(a)) if d[0]>0 and max(d[1:])<0]
def height(N):
    for m in range(4,N+1):
        for n in range(1,(m-1)//3+1):
            if gcd(m,n)==1:yield Q(m,n)
def generate(a):
    out=[]
    for d in ordered(a):
        lab=witness(a,d)
        if lab is None:
            lab=[[u,v,test(a,d,u,v)] for u,v in lift(a,d)]
        out.append([list(d),lab])
    return out
if __name__=='__main__':
    lo,hi=map(int,sys.argv[1:])
    for a in height(hi):
        if a.numerator<=lo:continue
        row=json.dumps([str(a),generate(a)])
        if '"-"' in row:print(row,file=sys.stderr,flush=True)
        print(row,flush=True)
