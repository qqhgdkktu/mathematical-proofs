#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using i64 = int64_t;
// V*m^2*z^4+...-U*m^2, tested in F_p only if n,m,V are units.
// r=m/n and U/V=a/b. Projective roots at infinity cannot then occur.
struct Test {
    int p;
    vector<int> inv;
    vector<vector<char>> possible;
    vector<char> cubic;
    explicit Test(int P):p(P),inv(p),possible(p,vector<char>(p)),cubic(p){
        for(int i=1;i<p;++i)for(int j=1;j<p;++j)if(i*j%p==1)inv[i]=j;
        // The extra root z=1 when r=1/2 produces c=0. Remove this
        // linear factor, or retain it for the separate PARI comparison.
        for(int z=0;z<p;++z){
            int a=(p-z*z%p*(z+3)%p)%p, b=(3*z+1)%p;
            if(!b){if(!a)fill(cubic.begin(),cubic.end(),1);}
            else cubic[a*inv[b]%p]=1;
        }
        for(int r=0;r<p;++r)for(int z=0;z<p;++z){
            int k=r*r%p, w=k*(z+1)%p*(z+1)%p, a=z*z%p*(w-1+p)%p,b=(w-z*z%p+p)%p;
            if(!b){if(!a)fill(possible[r].begin(),possible[r].end(),1);}
            else possible[r][a*inv[b]%p]=1;
        }
    }
    bool ok(int m,int n,int U,int V,bool full) const {
        if(!(m%p) || !(n%p) || !(V%p))return true;
        int ratio=(p+U%p)*inv[(p+V%p)%p]%p;
        if(!full && 2*m==n)return cubic[ratio];
        return possible[m%p*inv[n%p]%p][ratio];
    }
};
int main(int argc,char **argv){
    bool full = argc==3 && string(argv[2])=="--uncancelled";
    if(argc!=2 && !full)return 1;
    int X=atoi(argv[1]); if(X<1 || X>3000)return 1;
    // divs[F] lists exactly the first factors of F=f*c with f,c<=X.
    vector<vector<int>> divs(X*X+1);
    for(int i=1;i<=X;++i)for(int j=1;j<=X;++j)divs[i*j].push_back(i);
    vector<Test> filters;
    for(int p: {7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149})filters.emplace_back(p);
    i64 pairs=0,left=0,positive=0,ties=0;
    for(int n=1;n<=X;++n)for(int m=1;m*m<=n*n+X*X;++m){
        if(m==n || gcd(m,n)!=1)continue;
        int F=abs(m*m-n*n),G=n*n;
        for(int f:divs[F])for(int g:divs[G]){
            int c=F/f,d=G/g;
            for(int s=1;s*max(f,d)<=X;++s)for(int t=1;t*max(c,g)<=X;++t){
                int A=f*s,B=g*t,C=(m>n?1:-1)*c*t,D=d*s;
                int U=A*D,V=B*C;
                if(U<abs(V)||U==V||gcd(A,B)!=1||gcd(abs(C),D)!=1)continue;
                ++pairs; positive+=(V>0); ties+=(U==-V);
                bool keep=true;
                for(auto &check:filters)if(!check.ok(m,n,U,V,full)){keep=false;break;}
                if(keep){
                    ++left;
                    cout<<A<<" "<<B<<" "<<C<<" "<<D<<" "<<m<<" "<<n<<"\n";
                }
            }
        }
    }
    cerr<<"bound "<<X<<" pairs "<<pairs<<" survivors "<<left<<" positive "<<positive<<" ties "<<ties<<"\n";
}
