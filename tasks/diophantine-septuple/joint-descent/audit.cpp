// Independent direct enumeration. Compile with -O3 -std=c++17. No external headers.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <array>
#include <numeric>
#include <vector>
#include <utility>
using namespace std;
using Z=long long;
using W=__int128_t;
using Gaussian=pair<Z,Z>;
constexpr int P[]={2,3,5,7,11,13,17,19,23,29,31,37};
constexpr int N=12,ALL=1<<N,CUT=50000000;
Z product[ALL],prime_power[40],lift[40];
int tn[ALL],two[64][64],inert[40][40][40],squares[40][40],fourth[40][40];
int mod(W n,Z q){int a=n%q;return a<0?a+q:a;}
int vmask(W a){
    assert(a>0);int r=0;
    for(int j=0;j<N;j++)while(a%P[j]==0){a/=P[j];r^=1<<j;}
    return r;
}
void setup(FILE *table){
    vector<unsigned char> square(CUT+1);
    for(int x=0;x*x<=CUT;x++)square[x*x]=x?2:1;
    for(int mask=0;mask<ALL;mask++){
        Z d=1;
        for(int i=0;i<N;i++) if(mask>>i&1)d*=P[i];
        product[mask]=d;
        if(d>CUT)continue;
        int n=(d&1)?d:d/2, m=(d&1)?2:4;
        for(int z=0;8*z*z<=n;z++){
            int t=n-8*z*z, sign=z==0?1:(z%2?-2:2);
            for(int y=0;m*y*y<=t;y++)
                tn[mask]+=sign*(y==0?1:2)*square[t-m*y*y];
        }
        fprintf(table,"%lld %d\n",d,tn[mask]);
    }
    for(int p:P){
        for(int j=0;j<p;j++){
            squares[p][j*j%p]=1;fourth[p][j*j*j*j%p]=1;
        }
        if(p%4==1){
            Z h=1,t=p;
            while((h*h+1)%p)h++;
            for(int j=1;j<7;j++){
                while((W(h)*h+1)%(t*p))h+=t;
                t*=p;assert(h<t);
            }
            prime_power[p]=t;lift[p]=h;
        }
        if(p%4==3)for(int a=0;a<p;a++)for(int b=0;b<p;b++){
            bool can=!a;
            for(int j=0;j<p;j++)
                if((a*(1-6*j*j+j*j*j*j)-4*b*j*(1-j*j))%p==0)can=true;
            inert[p][a][b]=can;
        }
    }
    // Test the weaker 2-adic condition directly by residues.
    for(int a=0;a<64;a++)for(int b=0;b<64;b++)
        for(int j=0;j<64;j+=2){
            int z=(a*(1-6*j*j+j*j*j*j)-4*b*j*(1-j*j))&63;
            if(z%16==0)two[a][b]=1;
            for(int v=0;v<64;v++)if(((v*v-z)&63)==0||((v*v+z)&63)==0)two[a][b]=1;
        }
}
struct Vertex {Z a,b;int d,k,spin,mask;};
vector<Vertex> H;
bool admissible(W a,W b,int mask,int odd){
    if(((a|b)&3)==0){a/=4;b/=4;}
    if(!two[int(a&63)][int(b&63)])return false;
    for(int i:{1,3,4,7,8,10})if(odd>>i&1){
        int p=P[i];
        if(!inert[p][mod(a/p,p)][mod(b/p,p)])return false;
    }
    for(int i:{2,5,6,9,11})if(mask>>i&1){
        int p=P[i];
        Z m=prime_power[p],t=lift[p],A=a%m,B=b%m;
        Z x=(A+W(B)*t)%m,y=(A-W(B)*t)%m;
        assert(x&&y);
        int u=0,v=0;
        while(x%p==0){u++;x/=p;}
        while(y%p==0){v++;y/=p;}
        int c=mod(x,p),d=mod(y,p);
        if((u%2==0&&squares[p][2*c%p])||(v%2==0&&squares[p][2*d%p]))continue;
        if((u-v)%4)return false;
        if(u%2==1){
            bool ok=false;
            for(int j=1;j<p;j++)if(fourth[p][j]&&(j*d+c)%p==0)ok=true;
            if(!ok)return false;
        }
    }
    return true;
}
void generate(int i,Z a,Z b,int d,int k){
    if(i==N){
        if(!d&&(!k||tn[k]))return;
        if(!admissible(a,b,d|k,k))return;
        Z K=product[k];
        assert(W(a)*a+W(b)*b==W(K)*K*product[d]);
        int spin=d||a==-K?0:vmask(2*W(K)*(K+a));
        H.push_back({a,b,d,k,spin,k|d});
        return;
    }
    int p=P[i],r=1<<i;
    auto put=[&](Z x,Z y,int e){
        W A=W(a)*x-W(b)*y, B=W(a)*y+W(b)*x;
        assert(A==Z(A)&&B==Z(B));
        generate(i+1,Z(A),Z(B),d|((e&1)?r:0),k|((e&2)?r:0));
    };
    put(1,0,0);put(p,0,2);
    if(p==2)put(1,1,1);
    if(p%4==1)for(int x=1;x*x<p;x+=2)for(int y=2;y*y<p;y+=2)if(x*x+y*y==p){
        put(x,y,1);put(x,-y,1);put(x*x-y*y,2*x*y,2);
        for(int j:{-1,1})put(x*(x*x-3*y*y),j*y*(3*x*x-y*y),3);
    }
}
int link(Vertex i,Vertex j){
    int e=1;
    if(i.d==j.d){
        int k=i.d^i.k^j.k;
        if(!k)return 0;
        if(tn[k]){
            if(!i.d&&(i.spin^j.spin)!=1)return 0;
            e=2;
        }
    }
    return admissible(W(i.a)*j.a+W(i.b)*j.b,W(i.b)*j.a-W(i.a)*j.b,i.mask|j.mask,i.k^j.k)?e:0;
}
vector<vector<pair<int,int>>> adj;
int picked[7],caps[6]={};
Z cnt[8]={};
FILE *rows;
void visit(const vector<pair<int,int>>&left,int n,int used){
    cnt[n]++;
    if(n==7){
        array<Gaussian,7> X;
        for(int i=0;i<7;i++)X[i]={H[picked[i]].a,H[picked[i]].b};
        sort(X.begin(),X.end());
        for(int i=0;i<7;i++)fprintf(rows,"%lld %lld%c",X[i].first,X[i].second,i<6?' ':'\n');
        return;
    }
    for(auto [i,m]:left){
        if(used+m>1)continue;
        int mark[6],j=0;bool ok=true;
        for(int p:{2,5,13,29,37,3}){
            mark[j]=int(p==3?product[H[i].d]%3==2:product[H[i].d]%p==0);
            caps[j]+=mark[j];if(caps[j]>2)ok=false;j++;
        }
        if(ok){
            picked[n]=i;
            vector<pair<int,int>> next;
            if(n!=6){
                if(n==0)next=adj[i];
                else{
                    auto it=lower_bound(left.begin(),left.end(),make_pair(i,0));
                    for(auto [v,t]:adj[i]){
                        while(it!=left.end()&&it->first<v)it++;
                        if(it==left.end())break;
                        if(it->first==v&&used+m+t+it->second<=1)next.emplace_back(v,t+it->second);
                    }
                }
            }
            visit(next,n+1,used+m);
        }
        for(j=0;j<6;j++)caps[j]-=mark[j];
    }
}
int main(int argc,char **argv){
    assert(argc==3);
    FILE* table=fopen(argv[1],"w");rows=fopen(argv[2],"w");assert(table&&rows);
    setup(table);fclose(table);
    generate(0,1,0,0,0);generate(0,0,1,0,0);
    printf("direct vertices %zu\n",H.size());fflush(stdout);
    int n=H.size();
    vector<pair<int,int>> left;
    adj.resize(n);
    for(int i=0;i<n;i++){
        left.emplace_back(i,0);
        for(int j=i;j<n;j++){
            int r=link(H[i],H[j]);if(r)adj[i].emplace_back(j,r-1);
        }
    }
    visit(left,0,0);fclose(rows);
    printf("direct prefixes");for(Z c:cnt)printf(" %lld",c);puts("");
}
