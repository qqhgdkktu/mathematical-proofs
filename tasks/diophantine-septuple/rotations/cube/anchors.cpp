// Search odd multiples on y^2=x(x+1)(x+a^2).
// The only reason to discard a candidate is a nonsquare at good reduction.
#include <cstdint>
#include <cassert>
#include <algorithm>
#include <numeric>
#include <vector>
#include <iostream>
using namespace std;
#ifdef NDEBUG
#error assertions required
#endif
using Z=int64_t;
struct Pt{int x,y;};
struct Field{
 int p;
 vector<int> inv;
 vector<bool> sq;
 Field(int q):p(q),inv(q),sq(q){
   inv[1]=1;
   for(int t=2;t<p;t++)inv[t]=p-(p/t)*inv[p%t]%p;
   for(int t=0;t<p;t++){
     if(t)assert(inv[t]*t%p==1);
     sq[t*t%p]=true;
   }
 }
 int mod(Z a)const{a%=p;return a<0?a+p:a;}
 Pt add(Pt P,Pt Q,int A)const{
   if(P.x<0)return Q;
   if(Q.x<0)return P;
   int x=P.x,y=P.y,u=Q.x,v=Q.y;
   if(x==u&&(y+v)%p==0)return {-1,0};
   int m=x==u ? mod(Z(mod(3*x*x+2*(A+1)*x+A))*inv[mod(2*y)]) : mod((v-y)*inv[mod(u-x)]);
   int z=mod(m*m-(1+A)-x-u);
   return {z,mod(m*(x-z)-y)};
 }
};
bool prime(int p){
 for(int i=2;i*i<=p;i++)if(p%i==0)return false;
 return p>1;
}
constexpr int N=128, countA=50000;
int main(){
 vector<int> small;
 for(int i=2;i<=220000;i++)if(prime(i))small.push_back(i);
 auto sf=[&](Z a){
    for(Z q:small){if(q*q>a)return true;if(a%(q*q)==0)return false;}
    assert(false);return false;
 };
 vector<Field> fs;
 for(int q=1009;fs.size()<42;q++)if(prime(q))fs.emplace_back(q);
 Z tally[43]={},skips=0;
 vector<pair<int,int>> pairs;
 for(int i=0;i<N;i++)for(int j=0;j<i;j++)pairs.emplace_back(i,j);
 int n=0;
 for(Z b=10001;n<countA;b++){
    Z t=1+(b*137)%4000;
    if(gcd(b,t)!=1)continue;
    Z u=b*b+2*b*t-t*t,v=b*b-2*b*t-t*t,h=b*b+t*t;
    Z g=gcd(u,v);u/=g;v/=g;h/=g;
    if(v<=4000000||u<=v||!sf(u)||!sf(v))continue;
    assert(gcd(u,v)==1&&gcd(b,t)==1&&u<Z(220000)*220000);
    assert((__int128)u*u+(__int128)v*v==2*(__int128)h*h);
    n++;tally[0]+=pairs.size();
    vector<pair<int,int>> candidates=pairs;
    int round=0;
    for(const auto &F:fs){
       if(candidates.empty())break;
       int p=F.p;
       ++round;
       int a=F.mod(u*F.inv[v%p]),A=a*a%p;
       if(A==0||A==1){skips++;tally[round]+=candidates.size();continue;}
       Pt P{1,F.mod(2*h*F.inv[v%p])};
       assert(F.mod(P.y*P.y-2*(1+A))==0);
       Pt T=F.add(P,P,A),Q=P;
       int X[N];
       for(int i=0;i<N;i++){
          Q=F.add(Q,T,A);
          X[i]=Q.x;
          if(n<=8&&i<6&&Q.x>=0)cout<<"control "<<n<<" "<<u<<" "<<v<<" "<<h<<" "<<p<<" "<<2*i+3<<" "<<Q.x<<" "<<Q.y<<"\n";
       }
       size_t used=0;
       for(auto ij:candidates){
          int x=X[ij.first],y=X[ij.second];
          if(x<0||y<0||(F.sq[2*(x+y)%p]&&F.sq[2*(A+x*y)%p]))candidates[used++]=ij;
       }
       candidates.resize(used);
       tally[round]+=used;
    }
    for(auto ij:candidates)cout<<"candidate "<<u<<" "<<v<<" "<<2*ij.first+3<<" "<<2*ij.second+3<<"\n";
    if(n==countA)cout<<"last "<<b<<" "<<t<<" "<<u<<" "<<v<<"\n";
 }
 cout<<"anchors "<<n<<" pairs "<<tally[0]<<" skipped_bad_primes "<<skips<<"\nremaining";
 for(Z c:tally)cout<<" "<<c;
 cout<<"\n";
}
