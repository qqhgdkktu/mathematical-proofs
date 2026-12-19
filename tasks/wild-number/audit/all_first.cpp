// Auxiliary replay with just the first matching fixed. Compile for nine teams.

#include <algorithm>
#include <vector>
#include <string>
#include <iostream>
#include <array>
#include <map>
#include <cstdint>
#include <cassert>
#include <bit>
#include <numeric>
using namespace std;
#ifndef T
#define T 9
#endif
constexpr int n=T;
using P=array<int,n>;
using L=uint64_t;
struct Match {P f;L e;int h;};
vector<Match> facets;
int id[n][n],K;L al,at[n];
void recm(P f,int r,L w,int h){
 if(!r){facets.push_back({f,w,h});return;}
 int i=countr_zero(unsigned(r));r^=1<<i;
 for(int k=r;k;k&=k-1){
 int j=countr_zero(unsigned(k));f[i]=j;f[j]=i;
 recm(f,r^(1<<j),w|(1ull<<id[i][j]),h);
 }
}
void init(){
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
 at[i]|=1ull<<K;at[j]|=1ull<<K;id[i][j]=id[j][i]=K++;
 }
 al=(1ull<<K)-1;
 for(int i=0;i<n;i++){P f{};f[i]=i;recm(f,((1<<n)-1)^(1<<i),0,i);}
}
struct Cyc{P p,q;int weight;};
vector<Cyc> loops;
template<class F> void allcyc(F fn){
 P a; iota(a.begin(),a.end(),0);
 do{
 if(a[1]>a[n-1])continue;
 P p,q;
 for(int j=0;j<n;j++){p[a[j]]=a[(j+1)%n];q[p[a[j]]]=a[j];}
 fn(p,q);
 }while(next_permutation(a.begin()+1,a.end()));
}

#include <bitset>
struct Node{L mask;bitset<9216> allow;};
vector<Node> choices[n];
long long leaves=0;int mi=100000,ma=0;
long long counts[9217];
void list_all(int k,L used,const bitset<9216> &ok){
 if(k==n){
   leaves++;
   int c=ok.count();mi=min(mi,c);ma=max(ma,c);counts[c]++;
   return;
 }
 for(auto &a:choices[k])if(!(a.mask&used))list_all(k+1,used|a.mask,a.allow&ok);
}
bool pass(const P&f,const P&p,const P&q,int home){
 int i=home;
 unsigned visited=1<<i;
 for(int k=1;k<n;k++){
   i=k%2?p[f[q[i]]]:f[i];
   visited|=1u<<i;
 }
 return visited==(1u<<n)-1;
}
int main(){
 init();
 allcyc([](P p,P q){if(pass(facets[0].f,p,q,0))loops.push_back({p,q,0});});
 assert(loops.size()==9216);
 for(auto &a:facets)if(a.h&&!(a.e&facets[0].e)){
    Node x{a.e,{}};
    for(size_t j=0;j<loops.size();j++)if(pass(a.f,loops[j].p,loops[j].q,a.h))x.allow.set(j);
    choices[a.h].push_back(x);
 }
 list_all(1,facets[0].e,bitset<9216>().set());
 cout<<leaves<<' '<<mi<<' '<<ma<<' '<<counts[mi]<<' '<<counts[ma]<<endl;
}
