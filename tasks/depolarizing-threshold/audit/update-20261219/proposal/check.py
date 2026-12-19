from station import *
def metric(c):
 wt=np.array([0.,*map(float,os.getenv('WT','14,4,1.8,1,.75').split(','))])
 U=np.array([wt[5-np.array([scalar[row[0]][row[j]] for row in labels],int)[c.tup].sum(axis=1)] for j in (1,2)]).prod(axis=0)
 def scale(x,h=0,exp=1):
    m,mt=(c.M,c.MT) if h==0 else (c.LT,c.L)
    return mt@(U**exp*(m@x))
 return scale
def stat(c,scale,name,q=.221555):
    a=np.load(name+'.npz');eps=a['eps']
    g,A=directions(c,q)
    Q,R=np.linalg.qr(np.stack([scale(v) for v in A[:6]]).T)
    proj=lambda x:x-Q@(Q.T@x)
    z=scale(a['z'],0,-1)
    g=scale(g)-eps*c.I
    y=proj(z)
    print(name,'z norm',np.linalg.norm(z),'proj',np.linalg.norm(z-y),'drift',z@g/(z@c.I))
    p=[scale(a['p'+str(j)],j//2) for j in range(4)]
    d=[scale(a['p'+str(j)]-a['x'+str(j)],j//2,-1) for j in range(4)]
    err=proj(c.adj(p)-g)
    print('res',np.linalg.norm(err),'cosine',(err@z)/np.linalg.norm(err)/np.linalg.norm(z),'central',np.linalg.norm(z@Q))
    for k,i in enumerate(c.images(z)):
        h=k//2
        e=np.concatenate([np.linalg.eigvalsh(extract(p[k],b))/c.wt[h][b[0].start] for b in c.bs[h]])
        f=np.concatenate([np.linalg.eigvalsh(extract(i,b))/c.wt[h][b[0].start] for b in c.bs[h]])
        print('P rank',len(e),'small',[(e<a).sum().item() for a in [1e-10,1e-6,1e-4,1e-2]],'max',e.max(),'z-dual',np.linalg.norm(i-d[k]),'eig z',f.min(),f.max(),[(f>a).sum().item() for a in [0.,1e-7,1e-5,1e-3]])
if __name__=='__main__':
 c=Trial()
 for name in sys.argv[1:]:stat(c,metric(c),name)
