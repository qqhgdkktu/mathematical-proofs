from classify import *
import json
bank,known=read(Path(sys.argv[1]))
earlier={signature(map(Q,json.loads(row[6:]))) for row in open(sys.argv[2]) if row.startswith("IRREG ")}
assert len(earlier)==18
candidates={tuple(map(Q,row.split()[1:])) for row in open("irregular.log") if row.startswith("IRREG ")}
assert all(not any(reg(u) for n in (3,4,5) for u in choose(q,n)) for q in candidates)
old={signature(f) for t in known for f in choose(t,5)}
free=candidates-old
print("candidates",len(candidates),"in old",len(old&candidates),"outside",len(free),"previous 18 overlap",len(earlier&free),"outside both",len(free-earlier))
for t in sorted(free-earlier):
    print("TARGET",line(t))
