"""Right Pauli support, grouped by the size of its intersection with the exchange sites."""
from contact import *
def conditioned(C,q,ident=False):
    h=C.tup
    W=np.array([not scalar[j][r] for j,_,r in labels],int)
    a=target(q) if not ident else np.trace(B,axis1=1,axis2=2)[None,:]
    H=(a@B.reshape(42,-1)).reshape(-1,32,32)
    for z in [(0,3),(1,3),(3,4)]:
        S=swap(*z)
        y=tiny((H@S).reshape(-1,1024)@B.reshape(42,-1).T)
        terms={}
        for ids in [h,tr[h]]:
            right=W[ids]; w=right.sum(axis=1)
            for x,v,c in zip(a,y,factors):
                mask=((x[ids]!=0)|(v[ids]!=0)).all(axis=1)
                ii=np.flatnonzero(mask)
                X=x[ids[ii]];Y=v[ids[ii]]
                L={(0,0):1.}
                for bit in range(5):
                    new={}
                    for (r,k),u in L.items():
                        new[r,k]=new.get((r,k),0)+u*X[:,bit]
                        if r<4:
                            for l in (0,1):
                                new[r+1,k+l]=new.get((r+1,k+l),0)+u*Y[:,bit]*(right[ii,bit]==l)
                    L=new
                for (s,k),u in L.items():
                    if s==0 or (z==(3,4) and s>2):continue
                    for j in range(1,5):
                        if max(0,s+j-5)<=k<min(s,j):
                            key=(z,s,j,k)
                            if key not in terms:terms[key]=np.zeros(len(h))
                            keep=(w[ii]==j)
                            terms[key][ii[keep]]+=c*.5/math.comb(5,s)*u[keep]
        for key in sorted(terms):yield key,C.MT@(terms[key]*C.weights)
