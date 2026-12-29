// Search K4 in the graph of triple extenders q=(X(Q)/abc) on the induced curve.
// Inputs: marked triples from search.py with exact S and satellite ordinates.
// Sieve finite good reductions only. Equal signatures (including forbidden points)
// are always resolved over Q. Every reported triangle/pair is checked by search.py.
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using Z=long long;
using Rat=mpq_class;
struct Prime {
    int p;
    vector<int> inv;
    vector<uint8_t> good;
    Prime(int p):p(p),inv(p),good(p+1){
        inv[1]=1;
        for(int i=2;i<p;i++)inv[i]=p-p/i*inv[p%i]%p;
        for(int i=0;i<p;i++)good[(i*i+p-1)%p]=1;
    }
    int r(int x) const {return x<0 ? (x%p+p)%p:x%p;}
    int prod(int a,int b)const{return r(a*b);}
    int reduce(const Rat&v)const{
        int d=mpz_fdiv_ui(v.get_den_mpz_t(),p);
        return d?prod(mpz_fdiv_ui(v.get_num_mpz_t(),p),inv[d]):-1;
    }
};
struct Point {int x=-1,y=0;};
struct RPoint {Rat x=0,y=0; bool inf=true;};
struct Triple {
    Rat a,b,c,k,sy,A,B;
    int n;
    vector<Rat> z,y;
    bool read(){
        if(!(cin>>a>>b>>c>>sy>>n))return false;
        k=a*b*c;A=a*b+a*c+b*c;B=k*(a+b+c);
        z.resize(n);y.resize(n);
        for(int j=0;j<n;j++)cin>>z[j]>>y[j];
        return true;
    }
};
struct Op{int a,b;};
struct Table {
    int n,G;
    vector<Op> op;
    vector<vector<int>> word;
    vector<int> id;
    map<vector<int>,int> found;
    Table(int n,int L,int S):n(n),G(n+2) {
        vector<int> v(G);
        op.push_back({0,0});found[v]=0;
        for(int i=0;i<G;i++){v[i]=1;found[v]=int(op.size());op.push_back({0,0});v[i]=0;}
        for(int i=0;i<G-1;i++){v[i]=1;record(v);v[i]=0;}
        for(int w=1;w<=L;w+=2)gen(v,0,w,S);
        assert(id.size()==word.size());
    }
    int build(vector<int> v){
        int i=0;
        while(i<G && !v[i])i++;
        if(i==G)return 0;
        if(v[i]<0){for(auto &h:v)h=-h;return -build(v);}
        auto it=found.find(v);if(it!=found.end())return it->second;
        int j=G-1;while(!v[j])j--;
        int sg=v[j]>0?1:-1;v[j]-=sg;
        int m=build(v);
        v[j]+=sg;found[v]=int(op.size());
        op.push_back({m,sg*(j+1)});
        return int(op.size())-1;
    }
    void record(vector<int> v){word.push_back(v);id.push_back(build(v));}
    void gen(vector<int>&v,int i,int w,int S){
        if(i==G-1){
            if(w)return;
            int k=0,s=0;
            for(int j:v){s+=abs(j);if(!k && j)k=j;}
            if(k<0)return;
            for(int h=-S;h<=S;h++){
                if(s==1 && h==0)continue;
                v.back()=h;record(v);
            }
            v.back()=0;return;
        }
        for(int q=-w;q<=w;q++){v[i]=q;gen(v,i+1,w-abs(q),S);}
        v[i]=0;
    }
};
struct Rational {
    const Triple& T;
    const Table& U;
    vector<RPoint> tab;
    vector<bool> seen;
    Z calls=0;
    Rational(const Triple&t,const Table&u):T(t),U(u),tab(u.op.size()),seen(u.op.size(),false){
        tab[1]={0,t.k,false};tab[U.G]={1,t.sy,false};
        for(int i=0;i<T.n;i++)tab[2+i]={t.k*t.z[i],t.y[i],false};
        for(int i=0;i<=U.G;i++)seen[i]=true;
    }
    RPoint add(const RPoint&a,const RPoint&b,int s) {
        if(a.inf)return {b.x,s*b.y,b.inf};
        if(b.inf)return a;
        Rat u;
        if(a.x==b.x){
            if(a.y+s*b.y==0)return {};
            u=(3*a.x*a.x+2*T.A*a.x+T.B)/(2*a.y);
        }else u=(a.y-s*b.y)/(a.x-b.x);
        Rat z=u*u-T.A-a.x-b.x;
        return {z,u*(a.x-z)-a.y,false};
    }
    const RPoint& get(int k){
        assert(k>=0);
        if(!seen[k]){
            auto [i,j]=U.op[k]; assert(i>=0);
            tab[k]=add(get(i),get(abs(j)),j<0?-1:1);
            calls++;seen[k]=true;
        }
        return tab[k];
    }
    const RPoint& val(int i){return get(U.id[i]);}
};
struct Reduced {
    const Prime &F;
    int p,A,B,a,b,c,k,kinv;
    vector<Point> tab;
    vector<uint16_t> vals;
    Reduced(const Prime&f):F(f),p(f.p){}
    Point add(Point u,Point v,int s)const{
        if(u.x<0)return {v.x,F.r(s*v.y)};
        if(v.x<0)return u;
        int m;
        if(u.x==v.x){
            if(F.r(u.y+s*v.y)==0)return {};
            m=F.prod(F.r(3*u.x*u.x+2*A*u.x+B),F.inv[F.r(2*u.y)]);
        }else m=F.prod(u.y-s*v.y,F.inv[F.r(u.x-v.x)]);
        int z=F.r(m*m-A-u.x-v.x);
        return {z,F.r(m*(u.x-z)-u.y)};
    }
    bool fill(const Triple&T,const Table&U){
        a=F.reduce(T.a);b=F.reduce(T.b);c=F.reduce(T.c);
        if(min({a,b,c})<=0 || a==b || b==c || a==c)return false;
        k=F.prod(a*b%p,c);kinv=F.inv[k];
        A=F.r(a*b+b*c+a*c);B=F.prod(k,a+b+c);
        tab.resize(U.op.size());vals.resize(U.id.size());
        tab[1]={0,k};tab[U.G]={1,F.reduce(T.sy)};
        for(int i=0;i<T.n;i++){
            int z=F.reduce(T.z[i]),y=F.reduce(T.y[i]);
            if(z<0 || y<0)return false;
            tab[2+i]={F.prod(k,z),y};
        }
        for(int j=1;j<=U.G;j++) {
            auto [x,y]=tab[j];
            assert(y>=0 && F.r(y*y)==F.r((F.prod(x+A,x)+B)*x+k*k));
        }
        for(int j=U.G+1;j<int(U.op.size());j++){
            auto [l,h]=U.op[j]; assert(l>=0);
            tab[j]=add(tab[l],tab[abs(h)],h<0?-1:1);
        }
        for(int j=0;j<int(U.id.size());j++){
            int x=tab[U.id[j]].x;vals[j]=x<0?p:F.prod(x,kinv);
        }
        return true;
    }
    bool edge(int i,int j)const{
        int a=vals[i],b=vals[j];return a==p || b==p || F.good[(a*b)%p];
    }
};
struct Stats {
    Z raw=0,exactAdds=0,retained=0,compared=0,edges=0,tris=0,newTris=0,near=0,k4=0;
    void print(int n)const{
        cerr<<"rows="<<n<<" raw="<<raw<<" exactAdds="<<exactAdds<<" retained="<<retained<<" compared="<<compared<<" edges="<<edges<<" triangles="<<tris<<" nonseed="<<newTris<<" near="<<near<<" k4="<<k4<<'\n';
    }
};
int main(int argc,char **argv){
    if(argc!=6){cerr<<"usage: orbit odd_radius shift_radius primes maxrows labels.txt < cycles.dat\n";return 2;}
    int L=atoi(argv[1]),S=atoi(argv[2]),P=atoi(argv[3]),H=atoi(argv[4]);
    assert(L%2 && L>0 && L<=9 && S>=0 && P>=3 && P<=50);
    ofstream labels(argv[5]);assert(labels);
    vector<Prime> primes;
    for(int p=503;p<=1009;p+=2){
        bool yes=true;for(int j=3;j*j<=p;j+=2)if(p%j==0){yes=false;break;}
        if(yes)primes.emplace_back(p);
    }
    map<int,Table> tables;
    Stats stats;
    auto start=chrono::steady_clock::now();
    Triple T;
    int row=0;
    while((!H || row<H) && T.read()){
        row++;
        if(!tables.count(T.n)){
            tables.try_emplace(T.n,T.n,L,S);
            auto&v=tables.at(T.n).word;
            for(int j=0;j<int(v.size());j++){
                labels<<T.n<<" "<<j;for(int z:v[j])labels<<" "<<z;labels<<'\n';
            }
            labels.flush();
        }
        const Table&U=tables.at(T.n);
        stats.raw+=U.id.size();
        vector<Reduced> mods;mods.reserve(P);
        for(const auto&f:primes){
            mods.emplace_back(f);
            if(!mods.back().fill(T,U))mods.pop_back();
            if(int(mods.size())==P)break;
        }
        assert(int(mods.size())==P);
        Rational R(T,U);
        // Keep only distinct finite nonzero coordinates not in the marked triple.
        // Bucket comparisons, including with the forbidden coordinates, are exact.
        unordered_multimap<int,int> mapX;mapX.reserve(U.id.size()+6);
        vector<int> verts;
        for(int i=1;i<int(U.id.size());i++){
            int sig=0;
            for(int k=0;k<3;k++)sig=(sig<<10)|mods[k].vals[i];
            bool reject=false;
            for(int f=0;f<5;f++){
                int bad=0;
                for(int k=0;k<3;k++){
                    auto &h=mods[k];int rr[5]={0,h.p,h.a,h.b,h.c};
                    bad=(bad<<10)|rr[f];
                }
                if(sig==bad){
                    const RPoint&p=R.val(i);
                    if(p.inf || p.x==0 || p.x==T.k*T.a || p.x==T.k*T.b || p.x==T.k*T.c){reject=true;break;}
                }
            }
            if(reject)continue;
            auto [l,h]=mapX.equal_range(sig);
            for(;l!=h;l++)if(R.val(i).x==R.val(l->second).x){reject=true;break;}
            if(reject)continue;
            verts.push_back(i);mapX.emplace(sig,i);
        }
        stats.exactAdds+=R.calls;
        int n=verts.size();stats.retained+=n;stats.compared+=Z(n)*(n-1)/2;
        vector<vector<int>> adj(n);
        for(int u=0;u<n;u++)for(int v=u+1;v<n;v++){
            bool survives=true;
            for(const auto &m:mods)if(!m.edge(verts[u],verts[v])){survives=false;break;}
            if(survives){adj[u].push_back(v);adj[v].push_back(u);stats.edges++;}
        }
        set<vector<int>> out;
        int prev=0;
        vector<int> common;
        for(int i=0;i<n;i++)for(int j:adj[i])if(j>i){
            common.clear();
            set_intersection(adj[i].begin(),adj[i].end(),adj[j].begin(),adj[j].end(),back_inserter(common));
            for(int k:common)if(k>j){
                stats.tris++;if(verts[k]<=T.n)prev++;
                else {stats.newTris++;cout<<"T "<<row<<' '<<verts[i]<<' '<<verts[j]<<' '<<verts[k]<<'\n';}
            }
            for(int k:common)for(int w:common)if(k<w){
                vector<int> z={i,j,k,w};sort(z.begin(),z.end());
                if(!out.insert(z).second)continue;
                bool full=binary_search(adj[k].begin(),adj[k].end(),w);
                stats.near++;if(full)stats.k4++;
                cout<<(full?"F ":"N ")<<row;
                for(int v:z)cout<<' '<<verts[v];
                cout<<'\n';
            }
        }
        assert(prev>0);
        if(row%10000==0)stats.print(row);
    }
    stats.print(row);
    cerr<<"seconds="<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<'\n';
}
