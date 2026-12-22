// Verify the two-extension computation independently from the original CSV.
// C++17 and GMP. Use the same input table as shared_five.py.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using Z=mpz_class;
using Q=mpq_class;
using Row=vector<Q>;
using Labels=vector<Z>;
using Bits=array<uint64_t,4>;
constexpr int K=10;
const array<int,K> primes={23,29,73,79,83,89,97,101,103,107};

int residue(const Z &a,int p){return mpz_fdiv_ui(a.get_mpz_t(),p);}
bool square(const Z &x){return x>=0 && mpz_perfect_square_p(x.get_mpz_t());}
bool square(const Q &x){return square(x.get_num()) && square(x.get_den());}
struct Form {
    Z a,b,c;
    array<Bits,K> mask{};
    array<int,K> lead{},constant{};
};
void mark(Form& f, const Labels& values){
    for(int k=0;k<K;k++){
        int p=primes[k],a=residue(f.a,p),b=residue(f.b,p),c=residue(f.c,p);
        f.lead[k]=a;
        f.constant[k]=c;
        vector<bool> ok(p);
        for(int i=0;i<p;i++)ok[i*i%p]=true;
        vector<int> v;
        for(auto& x:values)v.push_back(residue(x,p));
        for(int t=1;t<p;t++){
            int y=((a*t+b)*t+c)%p;
            bool good=true;
            for(int i:v)if(!ok[(y+4*t*i)%p]){good=false;break;}
            if(!good)continue;
            // Collisions in this hash can only retain extra comparisons.
            int h=(t*p+y)%251;
            f.mask[k][h/64]|=uint64_t(1)<<(h%64);
        }
    }
}
bool keep(const Form& f,const Form& h){
    for(int k=0;k<K;k++){
        if(f.lead[k]==h.lead[k] || f.constant[k]==h.constant[k])continue;
        const auto &x=f.mask[k],&y=h.mask[k];
        if(!((x[0]&y[0])|(x[1]&y[1])|(x[2]&y[2])|(x[3]&y[3])))return false;
    }
    return true;
}
void roots(const Form &f, const Form &h,const Row& t, const Z& q, const Z& g,set<Q>& hits){
    Z a=f.a-h.a,b=f.b-h.b,c=f.c-h.c;
    auto test=[&](Z u,Z v){
        if(!u||!v)return;
        Z r=f.a*u*u+f.b*u*v+f.c*v*v;
        assert(r==h.a*u*u+h.b*u*v+h.c*v*v);
        if(r<=0 || !square(r))return;
        Q x(4*q*u*v,g*r);
        x.canonicalize();
        for(auto &z:t)if(x==z || !square(Q(1+z*x)))return;
        hits.insert(x);
    };
    if(!a){assert(b!=0 || c!=0); test(-c,b);return;}
    Z d=b*b-4*a*c;
    if(square(d)){Z w=sqrt(d);test(-b+w,2*a);test(-b-w,2*a);}
}
vector<Z> divisors(Z d){
    assert(d>0);
    vector<Z> a{1};
    for(int j=2;j<=10000 && d!=1;j++){
        Z power=1;
        size_t k=a.size();
        while(d%j==0){
            power*=j;d/=j;
            for(size_t m=0;m<k;m++)a.push_back(a[m]*power);
        }
    }
    assert(d==1);
    return a;
}
int main(){
    string s;
    getline(cin,s);
    map<Row,Row> index;
    set<Row> distinct;
    while(getline(cin,s)){
        stringstream in(s);
        string id,items;
        getline(in,id,',');getline(in,items,',');
        stringstream input(items);
        Row t;
        Q x;
        while(input>>x){x.canonicalize();assert(x!=0);t.push_back(x);}
        assert(t.size()==6);
        for(size_t i=0;i<t.size();i++)for(size_t j=0;j<i;j++)
            assert(t[i]!=t[j] && square(Q(1+t[i]*t[j])));
        for(int sign=0;sign<2;sign++){
            for(auto& z:t)z=-z;
            sort(t.begin(),t.end());
            assert(distinct.insert(t).second);
            for(size_t i=0;i<t.size();i++){
                Row v=t;v.erase(v.begin()+i);index[v].push_back(t[i]);
            }
        }
    }
    assert(distinct.size()==8776);
    uint64_t count=0,survive=0;
    int seen=0;
    for(const auto &[t,candidates]:index){
        assert(candidates.size()<=2);
        if(candidates.size()!=2)continue;
        Row negative;
        for(auto it=t.rbegin();it!=t.rend();it++)negative.push_back(-*it);
        if(negative<t)continue;
        assert(negative!=t);
        ++seen;
        Z q=1,g=0;
        for(auto& x:t){q=lcm(q,x.get_den());g=gcd(g,x.get_num());}
        Labels v{0};
        for(auto& x:t){
            Q a=x*q/g;
            assert(a.get_den()==1);
            v.push_back(a.get_num());
        }
        vector<vector<Form>> groups;
        set<Q> hits;
        for(size_t i=0;i<v.size();i++)for(size_t j=0;j<i;j++){
            Z delta=abs(v[i]-v[j]);
            vector<Form> group;
            for(auto& u:divisors(delta)){
                Z w=delta/u;
                Form f{u*u,-2*(v[i]+v[j]),w*w};
                mark(f,v);
                group.push_back(std::move(f));
            }
            for(const auto& a:groups){
                count+=group.size()*a.size();
                for(auto& f:group)for(auto& h:a)if(keep(f,h)){
                    ++survive;roots(f,h,t,q,g,hits);
                }
            }
            groups.push_back(std::move(group));
        }
        assert(hits.size()==2 && hits==set<Q>(candidates.begin(),candidates.end()));
        assert(!square(Q(1+candidates[0]*candidates[1])));
    }
    assert(seen==44 && count==2040870432ULL);
    cout<<"Five-element sets up to sign, comparisons, survivors, compatible pairs\n";
    cout<<seen<<" "<<count<<" "<<survive<<" 0\n";
}
