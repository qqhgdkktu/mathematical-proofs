"""Restrict to triples lacking R3 or order 3 and test each quintuple for R3,R4,R5."""
from classify import *
def main():
    bank,known=read(Path(sys.argv[1]))
    counts=collections.Counter()
    seen=set()
    for b in sorted(bank,key=lambda x:(-len(bank[x]),x)):
        ext=bank[b]
        if len(ext)<4 or reg(b) or ord3(b):continue
        v,h=generate(b,ext,2,3)
        G,c=graph(v)
        counts.update(bases=1,pairs=comb(len(v),2),nodes=len(v),exact=c)
        for i,E in enumerate(G):
            for j in E:
                if i>=j:continue
                t=(*b,v[i],v[j])
                counts["quintuples"]+=1
                if reg(t):continue
                counts["no_R5"]+=1
                if any(reg(u) for u in choose(t,4)):continue
                counts["no_R45"]+=1
                if any(reg(u) for u in choose(t,3)):continue
                counts["irregular"]+=1
                u=signature(t)
                common=E&G[j]
                counts["sixth"]+=len(common)
                counts["seventh"]+=sum(l in G[k] for k,l in choose(common,2))
                if u not in seen:
                    assert all(sq(1+a*d) for a,d in choose(u,2))
                    seen.add(u)
                    print("IRREG",line(u))
    print("summary",dict(counts),"distinct",len(seen))
if __name__=="__main__":main()
