// Independent rectangular search on each base. No denominator restrictions.
#include <cstdint>
#include <cmath>
#include <iostream>
#include <numeric>
#include <algorithm>
#include <cstdlib>
using namespace std;
using i64=int64_t;
bool square(i64 s) {
    if(s<0)return false;
    i64 r=sqrt((long double)s);
    while(r*r>s)--r;
    while((r+1)*(r+1)<=s)++r;
    return r*r==s;
}
int main(){
    i64 a[3],b[3],h;
    int index;
    while(cin>>index){
        h=200001;
        for(int i=0;i<3;i++){
            cin>>a[i]>>b[i];
            if(!cin || b[i]<=0 || max(abs(a[i]),b[i])>200000)return 2;
            h=min(h,max(abs(a[i]),b[i]));
        }
        if(h>2000)return 3;
        for(i64 d=1;d<=h;d++)for(i64 n=-h;n<=h;n++){
            if(!n)continue;
            int k=0;
            for(int i=0;i<3 && k+(3-i)>=2;i++){
                i64 w=b[i]*d;
                k+=square(w*(w+a[i]*n));
            }
            if(k>=2 && gcd(n,d)==1)cout<<index<<" "<<n<<" "<<d<<"\n";
        }
    }
    return cin.eof()?0:1;
}
