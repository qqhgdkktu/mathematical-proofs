from tangent import *
import sys
def axes():
    e=np.eye(8); f=unit(e[1]+e[2]+e[4]); h=unit(e[3]+e[5]+e[6]); p=unit(e[1]-e[2]); r=unit(e[6]-e[5])
    m=unit(e[7]-z*f/np.sqrt(3))
    for xs,ys in [([e[0],h],[m]),([m],[e[0],h]),([p],[r]),([r],[p])]:
        V=np.column_stack([X@x for x in xs]+[Y@y for y in ys])
        H=la.block_diag(V,V)
        B1=V.T@(B-2*np.outer(B@Y@a,B@Y@a))@V
        K=J(.74)-la.block_diag(B,B);assert np.linalg.norm(K@H-H@(H.T@K@H))<1e-12
        yield V,B1,H
def sdp(l,g=.94447,sub=2):
    import cvxpy as cp
    V,W,H=list(axes())[l]
    n=len(W)
    H=H-la.block_diag(2*np.outer(Y@a,Y@a)@B,2*np.outer(Y@a,Y@a)@B)@H
    A,P,R,Q=[cp.Variable((n,n),symmetric=True) for i in range(4)]
    p=cp.Variable()
    c=[A>>0,P>>0,R>>0,Q>>0,W-A-g*P-2*Q>>p*np.eye(n)]
    if sub<2:c+=[Q==0]
    if sub<1:c+=[R==0]
    def per(t):
        return A+(P+(t+.8*t*t)*R+(2-t+t*t)*Q)/(1-t)
    for t in np.r_[np.linspace(0,.95,23),.975,.99]:
        c+=[cp.bmat([[per(t),np.zeros((n,n))],[np.zeros((n,n)),per(-t)]])>>H.T@J(t)@H]
    prob=cp.Problem(cp.Maximize(p),c)
    prob.solve(solver='CLARABEL')
    print(l,sub,g,p.value,prob.status,flush=True)
    return np.array([t.value for t in [A,P,R,Q]])
if __name__=='__main__':
 for sub in [0,2]:
    r=[sdp(l,.94447,sub) for l in range(4)]
    np.savez('params%d.npz'%sub,*r)
