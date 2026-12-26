#include <cmath>
#include <vector>
#include <cstdint>
using namespace std;
struct elem{int p;double v;};
extern "C" int run(int n, int *ids, int *lookup, double *table, double *coeff, int num, int *indptr, int *indices, double *out,int lim){
  vector<elem> terms[5][42];
  for(int j=0;j<num;j++)for(int k=0;k<42;k++)for(int h=0;h<14;h++){
    double v=table[j*42*14+h*42+k];
    if(v!=0)terms[j][k].push_back({h,v});
  }
  int m=0;
  indptr[0]=0;
  double buf[2200]={};bool used[2200]={};int lst[2200];
  for(int t=0;t<n;t++){
    int l=0;
    for(int side=0;side<2;side++){
      int *w=ids+(side*n+t)*5;
      for(int i=0;i<num;i++){
        auto a=terms[i];
        for(auto u:a[w[0]])for(auto v:a[w[1]])for(auto x:a[w[2]])for(auto y:a[w[3]])for(auto z:a[w[4]]){
          int r=lookup[(((u.p*14+v.p)*14+x.p)*14+y.p)*14+z.p];
          if(r<0)continue;
          if(!used[r]){used[r]=true;lst[l++]=r;}
          buf[r]+=coeff[i]*u.v*v.v*x.v*y.v*z.v;
        }
      }
    }
    for(int j=0;j<l;j++){
      int k=lst[j]; if(m>=lim)return -1;
      if(fabs(buf[k])>1.e-13){indices[m]=k;out[m++]=buf[k]*.5;}
      buf[k]=0;used[k]=false;
    }
    indptr[t+1]=m;
  }
  return m;
}
