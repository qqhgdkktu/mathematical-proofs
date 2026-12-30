from joint import *
from local import candidates,support,local,code
def filter_local(a,dd):
    for p0 in (3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
        if p0 in support(a):continue
        poss=local(a,p0)
        dd=[d for d in dd if tuple(code(x,p0)for x in d) in poss]
    return dd
if __name__=="__main__":
 for i,a in enumerate(corpus()):
    dd=candidates(a)
    cut=filter_local(a,dd)
    print(json.dumps([str(a),len(dd),cut]),flush=True)
    if i%20==0:print(i+1,a,len(dd),len(cut),file=sys.stderr,flush=True)
