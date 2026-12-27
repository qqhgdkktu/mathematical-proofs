// Verify strict positivity on a simplex by adaptive edge bisection.
// Only integer inequalities certify a bound. No fast-math flags are needed.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;
using Z = int64_t;
using Wide = __int128;
constexpr Z unit = Z(1) << 30;
constexpr Z limit = Z(1) << 57;
constexpr int maxdim = 112;
using Point = array<Z,5>;
using Simplex = array<Point,5>;
using Pair = pair<Point,Point>;

void require(bool ok) {
    if (!ok) throw runtime_error("invalid data or subdivision limit");
}
bool bounded(Z x) { return x > -limit && x < limit; }

// Work in the upper triangle. Each new trailing block is a lower
// bound in Loewner order on the exact Schur complement.
bool positive(Z a[][maxdim], int n) {
    for (int k = 0; k < n; ++k) {
        const Z pivot = a[k][k];
        if (pivot <= 0) return false;
        for (int i = k+1; i < n; ++i) {
#ifndef INTEGER_DIVISION
            const double ratio = double(a[k][i]) / double(pivot);
#endif
            for (int j = i; j < n; ++j) {
                if (a[k][i] == 0 || a[k][j] == 0) continue;
#ifdef INTEGER_DIVISION
                const Wide quotient = Wide(a[k][i])*a[k][j] / pivot;
                if (quotient <= -2*limit || quotient >= 2*limit) return false;
                const Z q = Z(quotient);
#else
                // Floating point suggests a quotient. The residual check
                // below is exact and decisive even for a poor suggestion.
                const double guess = ratio * double(a[k][j]);
                if (!(abs(guess) < 2.0*limit)) return false;
                const Z q = Z(guess + (guess<0 ? -0.5 : 0.5));
#endif
                Wide residual = Wide(a[k][i])*a[k][j] - Wide(q)*pivot;
                if (residual < -pivot || residual > pivot) return false;
                a[i][j] -= q;
                if (!bounded(a[i][j])) return false;
            }
            a[i][i] -= n-k-1;
            if (a[i][i] <= 0) return false;
        }
    }
    return true;
}

struct Entry { int i, j; Z value; };
struct Cone {
    int d,n;
    vector<vector<Entry>> coef;
    map<Pair,bool> cache;
    Z leaves=0, passes=0, splits=0, depth=0;
    Z a[maxdim][maxdim];
    Cone(int d_, int n_) : d(d_), n(n_) {
        require(d==4 || d==5);
        require(0<n && n<=maxdim);
        coef.resize(n*(n+1)/2);
        for(int i=0;i<d;i++) for(int j=i;j<d;j++)
            for (auto &row:coef) {
                Z v;
                require(bool(cin>>v) && bounded(v));
                if(v) row.push_back({i,j,v});
            }
    }
    bool check(Point x, Point y) {
        if(y<x) swap(x,y);
        auto p=cache.emplace(Pair{x,y},false);
        if(!p.second) return p.first->second;
        Z w[5][5];
        for(int i=0;i<d;i++) for(int j=i;j<d;j++)
            w[i][j]=x[i]*y[j]+(i==j ? 0 : x[j]*y[i]);
        int pos=0;
        for(int i=0;i<n;i++) for(int j=i;j<n;j++){
            Wide s=0;
            for (const Entry &e:coef[pos++]) s+=Wide(w[e.i][e.j])*e.value;
            // Truncation toward zero loses less than one unit per entry,
            // as did the initial coefficient rounding in the generator.
            a[i][j]=Z(s/(Wide(unit)*unit))-(i==j ? 2*n : 0);
            require(bounded(a[i][j]));
        }
#ifdef INTEGER_DIVISION
        // Reverse the basis to change the order of the Schur complements.
        for(int i=0;i<n;++i) for(int j=i;j<n-1-i;++j)
            swap(a[i][j],a[n-1-j][n-1-i]);
#endif
        bool ok=positive(a,n);
        passes+=ok;
        return p.first->second=ok;
    }
    void visit(const Simplex &v, int level){
        depth=max(depth,Z(level));
        require(level<100 && splits<3000000);
        // Longest failed edge. Ordering affects speed only.
        vector<pair<Z,pair<int,int>>> edges;
        for(int i=0;i<d;i++) for(int j=i+1;j<d;j++){
            Z dist=0;
            for(int k=0;k<d;k++){
                Z delta=v[i][k]-v[j][k];
                dist+=delta*delta;
            }
            edges.push_back({dist,{i,j}});
        }
        sort(edges.rbegin(),edges.rend());
        for (const auto &edge:edges){
            int i=edge.second.first,j=edge.second.second;
            if(check(v[i],v[j])) continue;
            Point z{};
            for(int k=0;k<d;k++){
                Z s=v[i][k]+v[j][k];
                require(s%2==0);
                z[k]=s/2;
            }
            require(check(z,z));
            ++splits;
            for(int k:{i,j}){
                Simplex sub=v;
                sub[k]=z;
                visit(sub,level+1);
            }
            return;
        }
        ++leaves;
    }
    void run(){
        Simplex v{};
        for(int i=0;i<d;i++){
            v[i][i]=unit;
            require(check(v[i],v[i]));
        }
        visit(v,0);
        require(leaves==splits+1);
        cout<<leaves<<' '<<passes<<' '<<depth<<'\n';
    }
};

int main(){
    try {
        int d,n;
        require(bool(cin >> d >> n));
        Cone cone(d,n);
        cin >> ws;
        require(cin.eof());
        cone.run();
    } catch (const exception &e) {
        cerr << e.what() << '\n';
        return 1;
    }
}
