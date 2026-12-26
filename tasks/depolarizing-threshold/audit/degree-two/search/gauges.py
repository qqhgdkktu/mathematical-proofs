from face import *
def main():
 c=Trial()
 h=c.tup
 ix=np.flatnonzero(np.logical_and.reduce([np.array([not scalar[j][row[k]] for row in labels for j in [row[0]]])[h].sum(axis=1)<=2 for k in (1,2)]))
 h=h[ix]
 N0=np.array([np.sum(high[j][a]**2)*np.sum(high[j][b]**2)*(2*j+2) for j,a,b in labels])
 u=np.sqrt(N0[h].prod(axis=1).astype(float))*c.weights[ix]
 print('ix',len(ix),min(u),max(u))
 for k in range(4):
    T=(c.M if k<2 else c.LT)[ix]@sp.load_npz(f'fS{k}.npz')
    T=sp.csr_matrix(T);T.data[np.abs(T.data)<1.e-8]=0;T.eliminate_zeros()
    p=(T@T.T).tocoo(); connected=sp.csgraph.connected_components(p,directed=False)[1]
    den=p.data*u[p.col]/u[p.row]
    rs=np.random.default_rng(42).choice(den[abs(den)>1.e-8],1000)
    print(k,T.shape,T.nnz, p.nnz,max(np.bincount(connected)), 'fr',np.percentile([F(z).limit_denominator(10**6).denominator for z in rs],[0,20,50,80,100]))
    sp.save_npz('physical%d.npz'%k,T)
 np.savez('labels.npz',ix=ix,h=h,u=u)
if __name__=='__main__':main()
