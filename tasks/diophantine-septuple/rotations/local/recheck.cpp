// Independent enumeration in reverse prime order, including 61. C++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#include <string>
#include <set>
using namespace std;
using Line = array<long long,7>;
array<int,9> P={2,61,53,37,29,13,5,41,17};
array<int,10> Q={3,7,11,19,23,31,43,47,59,67};
int lim[10]={2,3,4,4,5,5,6,6,6,6};
int rows[9], H[180], chi_[180][9];
vector<int> K[128][2];
long cnt=0,partial=0,inside=0;
inline int w(int r){return __builtin_popcount(r);}
set<Line> answers;
int rank2(int n){
 int a[9];copy(rows,rows+n,a);
 int r=0;
 for(int mask=64;mask;mask/=2){
  int i=r;while(i<n && !(a[i]&mask))++i;
  if(i==n)continue;
  swap(a[r],a[i]);
  for(int j=r+1;j<n;++j)if(a[j]&mask)a[j]^=a[r];
  ++r;
 }
 return r;
}
void full(int eq){
 int f=0;for(int i=1;i<=6;++i)f^=rows[i];
 if((rows[0] && (f&~rows[0]))||w(f)>3||rank2(7)<5)return;
 ++partial;
 auto put=[&](int p){H[p]=0;for(int i=0;i<7;++i)H[p]^=rows[i]&chi_[p][i];};
 for(int p:Q)put(p);
 for(int p:P)put(p);
 vector<int> pairs;
 for(int i=1;i<=6;++i)if(w(rows[i])==2)pairs.push_back(i);
 for(int u:K[eq][1]){
  rows[7]=u;
  int next=eq&~(u^(u>>1));
  for(int v:K[next][1]){
   rows[8]=v;
   auto residue=[&](int p){return H[p]^(u&chi_[p][7])^(v&chi_[p][8]);};
   if(w(residue(3))>2||w(residue(7))>3)continue;
   bool skip=false;
   for(int i:pairs)if(w(residue(P[i])&rows[i])==1){skip=true;break;}
   if(skip)continue;
   for(int i=7;i<=8;++i){
    int p=P[i],r=rows[i],s=residue(p);
    int a=w(r&s), b=w(r)-a,c=w(s)-a;
    int o=(a+1)/2+(b+1)/2;
    if(o>2||c>(2-o)*(p==17?4:5)){skip=true;break;}
   }
   if(skip)continue;
   for(int i=2;i<10;++i)if(w(residue(Q[i]))>lim[i]){skip=true;break;}
   if(skip||rank2(9)!=7)continue;
   Line L;
   for(int k=0;k<7;++k){L[k]=1;for(int i=0;i<9;++i)if(rows[i]>>k&1)L[k]*=P[i];}
   sort(L.begin(),L.end());assert(answers.insert(L).second);
   ++cnt;if(!rows[1])++inside;
  }
 }
}
void dfs(int i,int eq){
 if(i==7){full(eq);return;}
 for(int r:K[eq][0]){rows[i]=r;dfs(i+1,eq&~(r^(r>>1)));}
}
int main(){
 for(int eq=0;eq<64;++eq)for(int r=0;r<128;++r){
  if((r&~(r>>1))&eq)continue; // Equal previous columns need nondecreasing bits.
  if(w(r)<=4)K[eq][1].push_back(r);
  if(w(r)<=2)K[eq][0].push_back(r);
 }
 for(int p=3;p<150;p+=2)for(int i=0;i<9;++i){
  if(P[i]==p)continue;
  bool found=false;for(int j=0;j<p;++j)if(j*j%p==P[i]%p)found=true;
  chi_[p][i]=found?0:-1;
 }
 dfs(0,63);
 cerr<<"prefixes "<<partial<<" total "<<cnt<<" up to 53 "<<inside<<"\n";
 for(auto L:answers){for(int i=0;i<7;++i)cout<<(i?" ":"")<<L[i];cout<<"\n";}
}
