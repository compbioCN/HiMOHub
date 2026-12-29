#include <cstdint>
#include <cmath>
using u=uint64_t;
extern "C" void simple(int n,const long long*p,const int*idx,const float*x,const u*key,u*hash,int*ng){
 for(int i=0;i<n;i++){
  u h=0;int k=0;
  for(auto j=p[i];j<p[i+1];++j){
   u s=key[idx[j]];if(!s||x[j]<=0)continue;
   k++;s+=((u)x[j]+1)*0x9e3779b97f4a7c15ULL;
   s=(s^(s>>30))*0xbf58476d1ce4e5b9ULL;s=(s^(s>>27))*0x94d049bb133111ebULL;h+=s^(s>>31);
  }
  hash[i]=h;ng[i]=k;
 }
}
