#include <iostream>
#include <numeric>
#include <cmath>
#include <cassert>
#include <cstdlib>
using I=long long;
using W=__int128;
static const int p=3*5*7*11*13;
bool squares[p];
int main(int argc,char** argv){
 int n=std::atoi(argv[1]);assert(n>0&&n<=10000);
 for(I i=0;i<p;i++)squares[i*i%p]=1;
 for(I Z=3;Z<=n;Z++)for(I X=1;X*2<Z;X++){
  I Y=Z-X;I g=std::gcd(X,Y);
  for(I D=X+1;D<=n;D++){
   if(D>=Y&&D<=Z){D=Z;continue;}
   I a=D*D-X*X,b=D*D-Y*Y,c=D*D-Z*Z;
   I r=(a*b)%p;
   if(!squares[(r*c)%p])continue;
   W z=(W)a*b*c;I u=std::sqrt((double)z);
   while((W)u*u>z)--u;
   while((W)(u+1)*(u+1)<=z)++u;
   if((W)u*u==z&&std::gcd(g,D)==1)
      std::cout<<X<<" "<<Y<<" "<<D<<" "<<u<<"\n";
  }
 }
}
