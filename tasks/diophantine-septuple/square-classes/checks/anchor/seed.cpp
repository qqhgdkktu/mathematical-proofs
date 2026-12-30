// g=gcd(Y-U,Z-W), Y-U=gf, Z-W=ge, P=gefh, 2Z=ge+fh.
#include <cstdint>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <numeric>
#include <algorithm>
#include <cassert>
using I=int64_t;
using Wide=__int128;
static bool qr[256],small[3465];
static I root(I a) {
    I b=std::sqrt((double)a);
    while(b*b>a)--b;
    while((b+1)*(b+1)<=a)++b;
    return b;
}
static bool square(Wide a){
    Wide l=0,u=Wide(1)<<62;
    while(u-l>1) {
        Wide m=(l+u)/2;
        if(m*m>a)u=m;else l=m;
    }
    return l*l==a;
}
int main(int argc,char**argv){
    assert(argc==2);I N=std::atoll(argv[1]);assert(N>0&&N<=1000000);
    for(I i=0;i<256;i++)qr[i*i%256]=true;
    for(I i=0;i<3465;i++)small[i*i%3465]=true;
    I ds=0,vs=0,prim=0,hit=0;
    for(I f=2;3*f+1<=2*N;f++){
        I H=(2*N-1)/f;
        for(I e=f/H+1;e<f;e++) {
            if(std::gcd(e,f)!=1) continue;
            for(I g=1;g*f<e*H && g*e<2*N-f;g++){
                I lo=g*f/e+1,hi=(2*N-g*e)/f;
                if(lo>hi)break;
                if((e%2==0||f%2==0)&&(g%2))continue;
                lo+=(lo^g)&1;
                for(I h=lo;h<=hi;h+=2) {
                    const I X=(f-e)*(h-g)/2, Y=(g*f+e*h)/2, Z=(g*e+f*h)/2;
                    if(X>=Y || ((X|Y)&1)==0) continue;
                    const I P=g*e*f*h, D2=X*X+P;
                    if(D2>=Y*Y || ((D2&7)!=1))continue;
                    const I V2=2*Y*Z-P;
                    if(!qr[V2&255]||!small[D2%3465]||!small[V2%3465])continue;
                    const I D=root(D2);
                    if(D*D!=D2)continue;
                    ds++;
                    const I V=root(V2);
                    if(V*V!=V2)continue;
                    vs++;
                    if(std::gcd(std::gcd(X,Y),D)>1) continue;
                    ++prim;
                    const I U=Y-g*f,W=Z-g*e;
                    assert(0<X&&X<D&&D<Y&&Z==X+Y&&Z<=N&&U>0&&W>0);
                    assert(U*U==X*X+Y*Y-D2&&W*W==X*X+Z*Z-D2&&V*V==Y*Y+Z*Z-D2);
                    const bool ok=square(Wide(P)*(Y*Y-D2)*(Z*Z-D2));
                    hit+=ok;
                    std::cout<<X<<" "<<Y<<" "<<Z<<" "<<D<<" "<<U<<" "<<W<<" "<<V<<" "<<ok<<"\n";
                }
            }
        }
    }
    std::cerr<<"Z<="<<N<<" after_mod_and_D="<<ds<<" after_V="<<vs<<" primitive="<<prim<<" seed="<<hit<<"\n";
}
