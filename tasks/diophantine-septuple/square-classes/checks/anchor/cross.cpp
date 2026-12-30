// Independent parametrization from (W+U)/X=m/n and (W-U)/X=p/q.
#include <cstdint>
#include <cmath>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
#include <algorithm>
using I=int64_t;
static bool ok[1024],oddtest[45045];
static I isqrt(I v){
    if (v<=0||!ok[v&1023]||!oddtest[v%45045])return 0;
    I t=std::sqrt(double(v));
    while (t*t>v) --t;
    while ((t+1)*(t+1)<=v) ++t;
    return t*t==v?t:0;
}
int main(int argc,char**argv){
    assert(argc==2);I N=std::atoll(argv[1]);assert(N>0&&N<=1000000);
    for(I i=0;i<1024;++i)ok[i*i%1024]=true;
    for(I i=0;i<45045;++i)oddtest[i*i%45045]=true;
    // p>=2, and p>=3 if the common denominator is 2.
    for(I m=4;3*m<2*N;++m){
        std::vector<I> ns;
        for(I n=1;3*n<m;++n)if(std::gcd(m,n)==1)ns.push_back(n);
        for(I p=2;p*m<2*N;++p){
            std::vector<I> qs;
            for(I q=1;q<p;++q)if(std::gcd(p,q)==1)qs.push_back(q);
            for(I n:ns){
                const I r=(m&n&p&1)?2:1;
                if (m*p>=r*N)continue;
                const I low=n*p/(m-2*n)+1, hi=(r*N-m*p)/n;
                if (low>hi||low>=p)continue;
                for(auto it=std::lower_bound(qs.begin(),qs.end(),low);it!=qs.end()&&*it<=hi;++it){
                    I q=*it;
                    const I b=(m&n&p&q&1)?2:1;
                    const I Z=(m*p+n*q)/b;
                    if(Z>N)continue;
                    const I x=2*n*q/b,y=(m*p-n*q)/b,u=(m*q-n*p)/b,w=(m*q+n*p)/b;
                    const I d2=x*x+y*y-u*u;
                    if(!ok[d2&1023])continue;
                    const I v2=Z*Z-x*x+u*u;
                    if(!ok[v2&1023])continue;
                    const I d=isqrt(d2);if(!(x<d&&d<y))continue;
                    const I v=isqrt(v2);if(!v)continue;
                    assert(x+y==Z&&u>0&&v>0&&w>0&&w*w+d2==x*x+Z*Z);
                    std::cout<<x<<" "<<y<<" "<<Z<<" "<<d<<" "<<u<<" "<<w<<" "<<v<<"\n";
                }
            }
        }
    }
}
