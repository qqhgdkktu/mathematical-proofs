// Independent all-pairs check. C++17 and GMP. See README for the invocation.
// No arithmetic on the large quadratic roots uses fixed-size integers.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Run with assertions
#endif
using Z = mpz_class;
using Q = mpq_class;
using Mask = std::uint64_t;
using namespace std;
constexpr array<int,6> primes = {11,13,17,19,23,29};
using Pair = pair<int,int>;
using Lists = array<vector<Pair>,primes.size()>;
struct Form {
    Z a,b,c;
    array<Mask,primes.size()> m{};
    array<int,primes.size()> lead{};
};
long mod(long x, int p) { return ((x%p)+p)%p; }
Lists admissible(const vector<long>& t){
    Lists l;
    for(size_t j=0;j<primes.size();++j){
        int p=primes[j];
        vector<bool> sq(p);
        for(int x=0;x<p;++x) sq[x*x%p]=true;
        for(int h=0;h<p;++h)for(int r=0;r<p;++r){
            bool ok=true;
            for(long b:t)if(!sq[mod(r+4*h*b,p)]){ok=false;break;}
            if(ok)l[j].emplace_back(h,r);
        }
        // If a list is too long, this prime is omitted entirely.
        if(l[j].size()>64)l[j].clear();
    }
    return l;
}
vector<Form> forms(long x,long y,const Lists& l){
    vector<Form> v;
    long d=labs(x-y);
    auto insert=[&](long a,long c){
        Form f{Z(a)*a,-2*(x+y),Z(c)*c};
        for(size_t j=0;j<l.size();++j){
            int p=primes[j];
            f.lead[j]=mod(mod(a,p)*mod(a,p),p);
            if(l[j].empty()){f.m[j]=1;continue;}
            for(auto [h,r]:l[j]){
                long m=mod(a,p)*h;
                long residue=m*m+mod(c,p)*mod(c,p)-2*mod(x+y,p)*h-r;
                f.m[j]=(f.m[j]<<1)|(mod(residue,p)==0);
            }
        }
        v.push_back(f);
    };
    for(long k=1;k<=d/k;++k)if(d%k==0){
        insert(k,d/k);
        if(k!=d/k)insert(d/k,k);
    }
    return v;
}
bool square(const Z& x){return x>=0 && mpz_perfect_square_p(x.get_mpz_t());}
void check(const Form& f,const Form& g,const vector<long>& t,const Z& l,const Z& d,vector<long>& repeats){
    Z a=f.a-g.a,b=f.b-g.b,c=f.c-g.c;
    auto test=[&](const Z& num,const Z& den){
        if(num==0)return;
        // Homogeneous coordinates suffice here. No reduction is needed.
        Z h=num*den, r=f.a*num*num+f.b*h+f.c*den*den;
        assert(r==g.a*num*num+g.b*h+g.c*den*den);
        if(r<=0)return;
        for(long x:t)if(!square(r+4*h*x))return;
        for(long x:t)if(4*h*l*l==r*d*d*x){repeats.push_back(x);return;}
        cerr<<"new distinct solution: "<<h<<" "<<r<<endl;
        exit(1);
    };
    if(a==0){
        if(b!=0)test(-c,b);
        else assert(c!=0);
        return;
    }
    Z D=b*b-4*a*c;
    if(square(D)){Z y=sqrt(D);test(-b+y,2*a);test(-b-y,2*a);}
}
int main(){
    static_assert(sizeof(long)>=8);
    string line,id,flag,fields;
    getline(cin,line);
    while(getline(cin,line)){
        stringstream in(line);
        getline(in,id,',');getline(in,flag,',');getline(in,fields);
        stringstream data(fields);
        Q r;
        vector<Q> original;
        Z l=1,d=0;
        while(data>>r){
            r.canonicalize();original.push_back(r);
            l=lcm(l,r.get_den());d=gcd(d,r.get_num());
        }
        assert(original.size()==6);
        vector<long> t{0};
        for(auto x:original){
            Q v=x*l/d;
            assert(v.get_den()==1 && abs(v)<(Z(1)<<49));
            t.push_back(v.get_num().get_si());
        }
        sort(t.begin(),t.end());
        assert(adjacent_find(t.begin(),t.end())==t.end());
        Lists filters=admissible(t);
        vector<vector<Form>> all;
        uint64_t count=0,survive=0;
        vector<long> repeats;
        for(size_t i=0;i<7;++i)for(size_t j=0;j<i;++j){
            auto v=forms(t[i],t[j],filters);
            for(const auto& u:all){
                count+=v.size()*u.size();
                for(const Form& a:u)for(const Form& b:v){
                    bool ok=true;
                    for(size_t k=0;k<primes.size();++k)if(!(a.m[k]&b.m[k]) && a.lead[k]!=b.lead[k]){ok=false;break;}
                    if(ok){++survive;check(a,b,t,l,d,repeats);}
                }
            }
            all.push_back(std::move(v));
        }
        cout<<id<<","<<l<<","<<d<<","<<count<<","<<survive<<",";
        sort(repeats.begin(),repeats.end());
        repeats.erase(unique(repeats.begin(),repeats.end()),repeats.end());
        for(size_t i=0;i<repeats.size();++i)cout<<(i?" ":"")<<repeats[i];
        cout<<endl;
    }
}
