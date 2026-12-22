// Compute the full AJ sieve on y^2 = product(1+d_i*u) over F_q.
// Rows of stdin are q and five reduced d_i. No order table is used.
// Outputs q, #C, #J, ord(D), followed by one 16-bit mask for each nonempty k.
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <utility>
#include <vector>
#include <algorithm>
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using namespace std;
struct Field {
    int p;
    vector<int> inv, chi;
    array<int,5> root;
    array<int,6> f{};
    array<int,16> torsion{}, ta{}, tb{};
    int red(int a) const { int b=a%p; return b<0 ? b+p:b; }
    Field(int q, const array<int,5> &d): p(q), inv(p), chi(p,-1) {
        assert(p>=5 && p<=4000);
        for(int i=2;i*i<=p;++i) assert(p%i);
        chi[0]=0;
        inv[1]=1;
        for(int i=1;i<p;++i) {
            chi[i*i%p]=1;
            if(i>1) inv[i]=p-(p/i)*inv[p%i]%p;
            assert(i*inv[i]%p==1);
        }
        f[0]=1;
        for(int i=0;i<5;++i){
            assert(0<d[i] && d[i]<p);
            root[i]=p-inv[d[i]];
            torsion[i+1]=1<<i;
            for(int j=i+1;j>=1;--j) f[j]=red(f[j]+d[i]*f[j-1]);
        }
        int k=6;
        for(int i=0;i<5;++i)for(int j=i+1;j<5;++j,++k){
            assert(root[i]!=root[j]);
            torsion[k]=(1<<i)+(1<<j);
            ta[k]=red(-root[i]-root[j]); tb[k]=red(root[i]*root[j]);
        }
    }
    pair<int,int> count() const {
        int n1=p+1, n2=p*p+1+p-5;
        int nonsq=2; while(chi[nonsq]!=-1) ++nonsq;
        vector<int> values(p);
        for(int s=0;s<=p/2;++s){
            int z=nonsq*(s*s%p)%p;
            for(int x=0;x<p;++x) values[x]=s?chi[red(x*x-z)]:chi[x];
            values.insert(values.end(),p,0);
            copy_n(values.begin(),p,values.begin()+p);
            int total=0;
            const auto *v=values.data()+p;
            for(int x=0;x<p;++x) total+=v[x-root[0]]*v[x-root[1]]*v[x-root[2]]*v[x-root[3]]*v[x-root[4]];
            values.resize(p);
            if(!s) n1+=total*chi[f[5]];
            else n2+=2*total;
        }
        assert((n1*n1+n2)%2==0);
        int N=(n1*n1+n2)/2-p;
        assert(N%16==0 && N>0);
        return {n1,N};
    }
    // Reduced Mumford divisors of degree <=2: U = u^2+a*u+b (or u+b), V=c+d*u.
    struct Div {int deg=0,a=0,b=0,c=0,d=0;};
    Div step(Div w) const {
        auto [deg,a,b,c,d]=w;
        if(!deg) return {1,0,0,1,0};
        if(!b && c==p-1) {
            if(deg==1) return {};
            return {1,0,a,red(c-a*d),0};
        }
        assert(b || c==1);
        if(deg==1) return {2,b,0,1,b?red((1-c)*inv[b]):red(f[1]*inv[2])};
        int h;
        if(b) h=red((1-c)*inv[b]);
        else if(a) h=red(red((f[1]-2*d)*inv[a])*inv[2]);
        else h=red(red(f[2]-d*d)*inv[2]);
        int e=red(d+h*a);
        int A=red(red(f[4]-h*h)*inv[f[5]]-a);
        int B=red(red(f[3]-2*h*e)*inv[f[5]]-a*A-b);
        return {2,A,B,red(h*B-1),red(h*A-e)};
    }
    int tmask(Div w) const {
        auto [deg,a,b,c,d]=w;
        assert(!c && !d);
        if(!deg) return 0;
        if(deg==1) for(int j=0;j<5;++j) if(b==p-root[j])return 1<<j;
        if(deg==2) for(int j=6;j<16;++j) if(a==ta[j] && b==tb[j])return torsion[j];
        assert(false); return -1;
    }
    int allowed(Div w) const {
        auto [deg,a,b,c,d]=w;
        int mask=0;
        if(!c && !d) {
            int H=tmask(w);
            for(int i=0;i<16;++i){
                int t=H^torsion[i];
                if(t>=16)t^=31; // Quotient by the full set of five Weierstrass points.
                if(!(t&(t-1)) || t==15) mask|=1<<i;
            }
            return mask;
        }
        if(deg==1) return 1;
        // A non-torsion divisor containing a branch point can cancel just that point.
        if(d){
            int r=red(-c*inv[d]);
            if(red((r+a)*r+b)==0) {
                for(int i=0;i<5;++i) if(root[i]==r)return 1<<(i+1);
                assert(false);
            }
        }
        // For T=(u^2+ta*u+tb,0), test existence of a quadratic interpolant.
        for(int i=6;i<16;++i)
            if((d*(tb[i]-b)-c*(ta[i]-a))%p==0)mask|=1<<i;
        return mask;
    }
    void run() const {
        auto [nc,N]=count();
        Div w;
        int n=0,half=-1;
        vector<pair<int,int>> pairs;
        do{
            if(n && !w.c && !w.d){ assert(half<0);half=n; }
            int mask=allowed(w);
            if(mask)pairs.emplace_back(n,mask);
            w=step(w); ++n;
            assert(n<=N);
        }while(w.deg);
        assert(N%n==0 && (n%2 ? half==-1 : 2*half==n));
        cout<<p<<' '<<nc<<' '<<N<<' '<<n;
        for(auto [k,t]:pairs)cout<<' '<<k<<' '<<t;
        cout<<'\n';
    }
};
int main(){
    ios::sync_with_stdio(false);
    int p;
    while(cin>>p){
        array<int,5> d{};
        for(int &z:d){cin>>z;assert(cin);}
        Field(p,d).run();
    }
}
