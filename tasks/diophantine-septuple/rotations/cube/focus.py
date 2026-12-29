"""Refine the two surviving planes of frontier.log, including the class 7."""
from boost import *
P=[(7,223,1561,1103,7721,245969,1721783),
   (7,9143,64001,45223,316561,245969,1721783)]
witness[7]=[(Q(25),Q(120))]
assert index(7)==4
assert 7 in extra(7,223) and pow(7,-1,223) in extra(7,223)
for D in P:
    qs=[2]+[p for p in primes(257) if p%8!=3]+[1103]
    live,q=sieve(D,qs)
    assert len(live)==4
    pools=[improved(d,223) for d in D]
    after=[(h,idx) for h,idx in live if directed(223,tuple(pools[i-1][idx[i-1]] for i in h))]
    assert len(after)==1 and after[0][0]==(4,5,6,1,2,3,7)
    h,idx=after[0]
    print('necessary only',tuple(D[i-1] for i in h),'orientation',idx)
