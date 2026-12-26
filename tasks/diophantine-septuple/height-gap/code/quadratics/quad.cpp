// Reduction of binary quadratics modulo odd primes. Discard only roots
// which cannot support a square value of the homogeneous sextic.
#include <iostream>
#include <vector>
#include <array>
#include <numeric>
#include <cmath>
#include <cstdint>
#include <algorithm>
using namespace std;
struct Table {
 int p;
 vector<uint64_t> masks;
 vector<int> starts;
};
int mod(int64_t x,int p){return (x%p+p)%p;}
int main(int argc,char **argv){
 if(argc!=2)return 2;
 int H=stoi(argv[1]); if(H>10000||H<=0)return 2;
 array<pair<int64_t,int64_t>,6> forms;
 int64_t k;
 if(!(cin>>k))return 2;
 for(auto &[x,y]:forms)if(!(cin>>x>>y))return 2;
 vector<Table> tests;
 int blocks=(2*H+64)/64;
 for(int p: {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103}){
  vector<int> sq(p),inv(p),F(p+1); 
  for(int j=0;j<p;j++){
   sq[j*j%p]=1;
   for(int l=1;l<p;l++) if(j*l%p==1)inv[j]=l;
  }
  for(int j=0;j<=p;j++){
   int u=mod(k,p);
   for(auto [x,y]:forms)u=mod(u*(j==p?mod(x,p):(mod(x,p)*j+mod(y,p))),p);
   F[j]=sq[u];
  }
  Table t{p,{},{}};
  for(int l=0;l<blocks;l++) t.starts.push_back(mod(-H+64*l,p));
  t.masks.resize(p*p*p);
  long long pass=0;
  vector<int> root(p,-1);
  for(int r=0;r<p;r++)root[r*r%p]=r;
  for(int a=0;a<p;a++)for(int b=0;b<p;b++){
   vector<int> good(p);
   for(int c=0;c<p;c++){
    int d=mod(b*b-4*a*c,p);
    if(!d)good[c]=1;
    else if(!a)good[c]=F[p] && F[mod(-c*inv[b],p)];
    else if(sq[d]){
     int r=root[d],e=inv[2*a%p];
     good[c]=F[mod((-b+r)*e,p)] && F[mod((-b-r)*e,p)];
    }else{
     int u=1;
     for(auto [xx,yy]:forms){
      int x=mod(xx,p),y=mod(yy,p);
      u=mod(u*(a*y*y-b*x*y+c*x*x),p);
     }
     good[c]=sq[u];
    }
    pass+=good[c];
   }
   uint64_t bits=0; for(int j=63;j>=0;j--)bits=2*bits+good[j%p];
   for(int j=0;j<p;j++){
    t.masks[(a*p+b)*p+j]=bits;
    bits=(bits>>1)|(uint64_t(good[(j+64)%p])<<63);
   }
  }
  if(pass*100<83LL*p*p*p)tests.push_back(std::move(t));
 }
 cerr<<"tests "<<tests.size()<<" H "<<H<<"\n";
 long long count=0;
 vector<const uint64_t*> rows(tests.size());
 for(int A=1;A<=H;A++)for(int B=-H;B<=H;B++){
  for(size_t j=0;j<tests.size();j++){
   auto &t=tests[j]; int p=t.p;
   rows[j]=&t.masks[(A%p*p+mod(B,p))*p];
  }
  for(int j=0;j<blocks;j++){
   uint64_t bits=~uint64_t(0);
   for(size_t l=0;l<tests.size()&&bits;l++)bits&=rows[l][tests[l].starts[j]];
   while(bits){
    int C=-H+64*j+__builtin_ctzll(bits);bits&=bits-1;
    if(C>H||gcd(A,gcd(B,C))!=1)continue;
    int d=B*B-4*A*C;
    if(d>=0&&int(sqrt(d))*int(sqrt(d))==d)continue;
    cout<<A<<" "<<B<<" "<<C<<"\n";
    count++;
   }
  }
 }
 cerr<<"survivors "<<count<<"\n";
}
