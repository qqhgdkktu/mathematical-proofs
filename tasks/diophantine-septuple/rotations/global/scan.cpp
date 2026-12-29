// Necessary conditions on Gaussian orientations and local norm classes.
// Enumerate nondecreasing sequences of weak classes, including repetitions.
// Example: clang++ -O3 -std=c++17 scan.cpp -o scan && ./scan 73 7
#ifdef NDEBUG
#error Assertions required
#endif
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <algorithm>
#include <vector>
#include <numeric>
using namespace std;
using Z=long long;
using Bits=__uint128_t;
int pc(int x){return __builtin_popcount(x);}
int lsb(int x){return __builtin_ctz(x);}
int parity(int x){return __builtin_parity(x);}
int ch(Z n,int p){
 n=(n%p+p)%p;assert(n);
 int t=1;
 for(int i=1;i<=(p-1)/2;i++)t=t*n%p;
 return t==p-1;
}
const int P[]={2,5,13,17,29,37,41,53,61,73,89,97,101,109};
const int Q[]={3,7,11,19,23,31,43,47,59,67};
const int cap[]={2,3,4,4,5,5,6,6,6,6};
constexpr int MX=14,M=1<<MX;
int m,N,A=0,goal,skip=0;
Z val[M];
int mult[MX]={},unit[MX]={},beta[MX]={};
struct Term{int x,y;};
Term place[M][MX];
int half[M];
uint64_t flag[M],limit=0,high=0;
struct System{
 Bits row[1+7*(MX+1)]={};
 int used[128]={},n=0;
 bool push(Bits v){
    while(v>1){
       int b=uint64_t(v>>64)?127-__builtin_clzll(v>>64):63-__builtin_clzll((uint64_t)v);
       if(row[b])v^=row[b];
       else{used[n++]=b;row[b]=v;return true;}
    }
    return v==0;
 }
 void back(int a){while(n>a)row[used[--n]]=0;}
}sys;
Bits at(int i,int mask){return (mask&1)^(Bits(mask&~1)<<(i*(m+1)));}
int ga[MX],gb[MX],rt[MX];
void prepare(){
 for(int t=1;t<m;t++){
    int p=P[t];
    for(int u=1;u*u<p;u+=2)for(int v=2;v*v<p;v+=2)if(u*u+v*v==p)ga[t]=u,gb[t]=v;
    for(int r=1;r<p;r++)if((ga[t]+gb[t]*r)%p==0)rt[t]=r;
    assert(ga[t]&&rt[t]);
    if(p%8==5)A|=1<<t;
    for(int j=0;j<m;j++)if(j!=t&&ch(P[j],p))unit[t]|=1<<j;
 }
 for(int z=0;z<10;z++){limit|=uint64_t(7-cap[z])<<(4*z);high|=uint64_t(8)<<(4*z);}
 for(int d=1;d<N;d++){
    val[d]=1;
    for(int j=0;j<m;j++)if(d>>j&1)val[d]*=P[j];
    for(int z=0;z<10;z++)if(ch(val[d],Q[z]))flag[d]|=uint64_t(1)<<(4*z);
    half[d]=(d&1)?1:(parity(A&d)?2:0);
    for(int t=1;t<m;t++){
       int p=P[t],r=rt[t],x=0,y=0;
       bool h=p%8==5;
       if(h)x^=4; // bit 2 is u
       if(d&1)x^=ch(1+r,p);
       for(int a=d&~1;a;a&=a-1){
          int j=lsb(a);
          x^=ch(t==j?2*ga[t]:ga[j]+r*gb[j],p);
          if(unit[t]>>j&1)x^=1<<(j+2);
       }
       if(d>>t&1){
          if(h)x^=1;
          if(parity(unit[t]&d))x^=(1<<(t+2))|1;
       }else if(parity(unit[t]&d))y^=1<<(t+2);
       place[d][t]={x,y};
    }
 }
}
bool eq(int i,int d,int j,int f){
 int x=(f&1)?2:0,y=0; // bit 1 is rho
 for(int q=f&~1;q;q&=q-1){
    auto g=place[d][lsb(q)];
    x^=g.x;y^=g.y;
 }
 return sys.push(at(i,x)^at(j,y));
}
Z seen[8]={},ranks[8][8]={};
int pathx[8],cnt[MX][3]={};
int alg_rank(int s){
 int b[MX]={};int k=0;
 for(int i=0;i<s;i++)for(int x=pathx[i];x;){
    int j=lsb(x);
    if(b[j])x^=b[j];else{b[j]=x;k++;break;}
 }
 return k;
}
bool fast(int i,int d){
 for(int j=0;j<i;j++){
    int f=pathx[j];
    if(half[d]==1&&half[f]==1&&!sys.push(at(i,4)^at(j,4)^1))return false;
    for(int q=d&f&~1;q;q&=q-1){
       int a=lsb(q),z=parity(unit[a]&(d^f));
       if((A>>a&1)||z){
          if(z&&(A>>a&1))return false;
          if(!sys.push(at(i,1<<(a+2))^at(j,1<<(a+2))^z))return false;
       }
    }
    if(!eq(i,d,j,f)||!eq(j,f,i,d))return false;
 }
 return true;
}
bool admit(int n,int d){
 for(int a=1;a<m;a++){
    int t=(d>>a&1)?parity(d&unit[a]):2;
    if(t==2&&!parity(d&unit[a]))continue;
    int x=cnt[a][0]+(t==0),y=cnt[a][1]+(t==1),z=cnt[a][2]+(t==2);
    if(A>>a&1){
       if(x+y>2||(x&&y))return false;
    }else{
       int avail=2-(x+1)/2-(y+1)/2;
       int cap=(P[a]==17?4:P[a]==41?5:P[a]==89?6:7);
       if(z>avail*cap)return false;
       if(z&&x+y==2){
          // Exactly one root may be occupied, so these two bits must coincide.
          int u=-1;
          for(int i=0;i<=n;i++)if(pathx[i]>>a&1){
             if(u<0)u=i;
             else if(!sys.push(at(u,1<<(a+2))^at(i,1<<(a+2))))return false;
          }
       }
    }
 }
 return true;
}
void change(int d,int z){
 for(int a=1;a<m;a++){
    int t=(d>>a&1)?parity(d&unit[a]):2;
    if(t!=2||parity(d&unit[a]))cnt[a][t]+=z;
 }
}
void dfs(int i,const vector<int>&pool,uint64_t F,int odd,int five){
 seen[i]++;
 if(i==goal){
    int r=alg_rank(i);ranks[i][r]++;
    cout<<r;for(int j=0;j<i;j++)cout<<" "<<val[pathx[j]];cout<<"\n";
    return;
 }
 int base=sys.n;vector<int> alive;
 for(int d:pool){
    if(((F+flag[d])&high))continue;
    int x=odd+(half[d]==1),y=five+(half[d]==2);
    if(x>2||y>3||(x&&y))continue;
    pathx[i]=d;sys.back(base);
    if(half[d]==2&&!sys.push(at(i,4)))continue;
    if(!eq(i,d,i,d)||!admit(i,d)||!fast(i,d))continue;
    if(x==2){
       bool ok=true;
       for(int j=0;j<=i;j++)if(half[pathx[j]]==0&&!sys.push(at(j,4))){ok=false;break;}
       if(!ok)continue;
    }
    if(skip&&alg_rank(i+1)<i+1)continue;
    alive.push_back(d);
 }
 sys.back(base);
 for(int j=0;j<(int)alive.size();j++){
    int d=alive[j];pathx[i]=d;
    if(half[d]==2){bool pushed=sys.push(at(i,4));assert(pushed);}
    bool ok=eq(i,d,i,d)&&admit(i,d)&&fast(i,d);assert(ok);
    if(odd+(half[d]==1)==2){
       for(int h=0;h<=i;h++)if(half[pathx[h]]==0){bool good=sys.push(at(h,4));assert(good);}
    }
    change(d,1);
    vector<int> tail(alive.begin()+j,alive.end());
    dfs(i+1,tail,F+flag[d],odd+(half[d]==1),five+(half[d]==2));
    change(d,-1);sys.back(base);
 }
}
int main(int argc,char**argv){
 assert(argc>=3);
 int b=atoi(argv[1]);goal=atoi(argv[2]);skip=argc>3;
 assert(b<=97&&b>=2&&goal>=1&&goal<=7);
 while(m<MX&&P[m]<=b)m++;
 N=1<<m;prepare();
 vector<int>all;for(int d=1;d<N;d++)all.push_back(d);
 dfs(0,all,limit,0,0);
 for(int i=0;i<=goal;i++)cerr<<seen[i]<<" ";
 cerr<<"ranks";for(int i=0;i<=goal;i++)cerr<<" "<<ranks[goal][i];cerr<<"\n";
}
