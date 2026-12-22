from cone import *
def meas(l):
    V,W,H=list(axes())[l]
    H=H-la.block_diag(2*np.outer(Y@a,Y@a)@B,2*np.outer(Y@a,Y@a)@B)@H
    return V,W,H
def candidate(l,g,r,tmax=1):
    import cvxpy as cp
    V,W,H=meas(l)
    n=len(W)
    P=cp.Variable((n,n),symmetric=True)
    p=cp.Variable()
    mask=np.diag([1.] * [2,1,1,1][l]+[0.] * [1,2,1,1][l])
    A=W-g*P-p*mask
    c=[A>>1.e-5*np.eye(n),P>>1.e-5*np.eye(n)]
    def per(t):
        return A+P/(1-t)
    for t in np.r_[np.linspace(0,.95,26),.975,.99,.999,.99999]:
        c+=[cp.bmat([[per(t),np.zeros((n,n))],[np.zeros((n,n)),per(-t)]])-H.T@J(t)@H>>1.e-5*np.eye(n*2)]
    prob=cp.Problem(cp.Maximize(p),c)
    prob.solve(solver='CLARABEL')
    print(l,g,p.value,prob.status,flush=True)
    return np.round(P.value,r)
def inspect(l,P,g,margin=.0002):
    V,W,H=meas(l)
    def block(t,z):return W+P*(1/(1-z)+(t-z)/(1-z)**2-g)-margin*np.diag([1.] * [2,1,1,1][l]+[0.] * [1,2,1,1][l])
    def L(t,z):return eig(la.block_diag(block(t,z),block(-t,-z))-H.T@J(t)@H)[0]
    def dive(x,y,n):
        if n>15:raise Exception((x,y,n,L(x,x),L(y,x)))
        z=(x+y)/2 if y<1 else x
        if min(L(x,z),L(y,z))>=1e-8:return 1
        return dive(x,(x+y)/2,n+1)+dive((x+y)/2,y,n+1)
    print(P, eig(P),eig(W-g*P),dive(0,1,0))
if __name__=='__main__':
    g=float(sys.argv[1]);r=int(sys.argv[2])
    for l in range(4):
        P=candidate(l,g,r)
        inspect(l,P,g,float(sys.argv[3]))
