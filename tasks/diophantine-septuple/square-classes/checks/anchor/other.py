from height import *
def additional(a):
    kept=set(ordered(a))
    for d in filter_local(a,candidates(a)):
        if d in kept:continue
        lab=None if a==Q(97,15) else witness(a,d)  # two short second-level witnesses
        if lab is None:
            lab=[[u,v,test(a,d,u,v)]for u,v in lift(a,d)]
        yield list(d),lab
if __name__=='__main__':
    for a in height(100):
        row=json.dumps([str(a),list(additional(a))])
        if '"-"' in row:print(row,file=sys.stderr,flush=True)
        print(row,flush=True)
