"""Read from the directory containing the two Python lists."""
from pathlib import Path
import sys
def canonical(lines,n):
 rows=[tuple(sorted(map(int,s.split())))for s in lines]
 assert len(set(rows))==len(rows)==n and all(len(r)==7 for r in rows)
 return set(rows)
def expected(name,n):
 return canonical(Path(__file__).with_name(name).read_text().splitlines(),n)
B61=canonical(sys.stdin,4078)
B53={r for r in B61 if not any(d%61==0 for d in r)}
B41={r for r in B53 if not any(d%53==0 for d in r)}
assert B61==expected('upto61.txt',4078)
assert B53==expected('candidates17.txt',17)
assert not B41
print('independent agreement up to 41,53,61:',len(B41),len(B53),len(B61))
