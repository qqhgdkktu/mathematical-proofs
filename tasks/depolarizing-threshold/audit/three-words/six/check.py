"""Numerical replay, independent Pauli sums, exact product distances, certificate log coverage."""
from quotient import np,here,weight,balance,tilted,unit,objective,exact,ent,perms,base
from interval import cases
from radius import mat,adj,arb,positive,balls,check_constants
from purity import key,max_purity,F
import itertools,sys
def control():
    rng=np.random.default_rng(20261226665)
    a,b=[unit(rng.normal(size=64)+1j*rng.normal(size=64)) for _ in range(2)]
    X=np.array([[0,1],[1,0]])
    Z=np.diag([1,-1]);Y=1j*X@Z
    E=0
    for word in itertools.product((X,Y,Z),repeat=6):
        P=np.eye(1)
        for g in word:P=np.kron(P,g)
        E+=abs(np.vdot(a,P@b))**2/64
    assert abs(E-weight(a,b)[0])<2.e-15
    x=np.stack((a,b)).ravel().view(float)
    for p,beta in itertools.product((1.07,1.5),(-.035,0,.035)):
        d=unit(rng.normal(size=256));s=1e-6
        f=lambda t:tilted(x+t*d,p,beta)
        assert abs(f(0)[1]@d-(f(s)[0]-f(-s)[0])/(2*s))<3.e-9
    print('PASS 729 Pauli words and six gradient controls',E)
def far(u,distance):
    # For every bipartition, rule out any Schmidt coefficient >= 1-distance^2/2.
    for cut in perms:
        L=mat(u[cut])
        n=(adj(mat(u[:,None]))*mat(u[:,None]))[0,0].real
        positive(mat(np.eye(cut.shape[0]))*n*(1-arb(distance)**2/2)**2-L*adj(L))
def check():
    A=np.load(here/'quotient.npz',allow_pickle=False)
    r,U=A['rows'],A['U']
    assert r.shape==(144,33) and U.shape==(144,3,2,64)
    assert np.max(abs(np.linalg.norm(U,axis=-1)-1))<2.e-15 and r[:,-1].max()<2.3e-9
    assert len({key(pair[2,0]) for pair in U})==144
    near=np.flatnonzero(r[:,24]<2.e-14)
    assert near.tolist()==[11,34,64,88,128]
    assert np.count_nonzero(r[:,24]>.00114645)==139
    count=0
    for i,stages in enumerate(U):
        kind,p,beta=r[i,:3]
        assert (kind,p,beta)==((i//6)%4,(1.07,1.5)[i%2],(-.035,.035,0.)[(i//2)%3])
        for stage,(u,v) in enumerate(stages):
            x=stages[stage].copy().ravel().view(float)
            h=ent(u)[0];b=np.mean((h[:10]+1.e-6)**(-8))**(-.125)
            assert abs(b-balance(u)[0])<2.e-14
            f=objective(x)[0]
            E=weight(u,v)[0]
            score=(f/b**p-(beta if stage==0 else 0)*E) if stage<2 else f
            gap,_,e=exact(u)
            values=[score,gap,.5-e[-2],h[:10].min(),h.min(),b,E,gap/b]
            col=5+9*stage
            assert np.max(abs(r[i,col:col+7]-values[:7]))<2.e-12
            assert abs(values[-1]-r[i,col+7])<(2.e-9 if i in near and stage==2 else 1.e-11)
        h=1-max_purity(u)
        if i in near:assert h<F('5.45e-13')
        if h>F('.3'):
            assert r[i,24]>.00144524
            far(u,'.45')
            count+=1
        else: assert h<F('1.47e-10')
    assert count==48
    far(U[59,2,0],'.74')
    for beta in (-.035,0,.035):
        v=r[r[:,2]==beta,11]
        assert len(v)==48
        print('beta, average weight-six transition energy',beta,v.mean())
    print('PASS 432 stages and 144 distinct one-site signatures, 5 near products, 48 farther than .45, #59 farther than .74')
    for row in balls: check_constants(row)
    if '--logs' not in sys.argv:return
    expected=dict(cases(r))
    assert sum(F('.5')-F(b)>F('.00114645') for b in expected.values())==139
    assert min(F('.5')-F(b) for i,b in expected.items() if r[i,27]>.3)>F('.00144524')
    assert F('.5')-F(expected[59])>F('.00405')
    old=F('.00405')*F('.06')/(F('.853')**3+((1+F('.705')**2)/2)**3)
    assert F('.00023364')<old<F('.00023365')
    for j in (0,1):
        lines=(here/('interval-%d.log'%j)).read_text().splitlines()
        assert len(lines)==73 and lines[-1]=='PASS all-W interval tests 72'
        for line in lines[:-1]:
            i,b,msg=line.split(maxsplit=2)
            assert expected.pop(int(i))==b and F(b)<=F(1,2)
            assert msg.startswith(('two lowest modes','strict diagonal dominance'))
    assert not expected
    lines=(here/'radius.log').read_text().splitlines()
    assert len(lines)==6 and lines[-1]=='PASS five closed balls'
    for row,line in zip(balls,lines[:-1],strict=True):
        assert tuple(line.split()[:6])==tuple(map(str,row))
    print('PASS 144 interval records and 5 balls; run interval.py and radius.py for certified replay')
if __name__=='__main__':control();check()
