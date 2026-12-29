#include <cstdint>
#include <cmath>
#include <algorithm>
using u=uint64_t;
static inline u mix(u h){
 h+=0x9e3779b97f4a7c15ULL;
 h=(h^(h>>30))*0xbf58476d1ce4e5b9ULL;
 h=(h^(h>>27))*0x94d049bb133111ebULL;
 return h^(h>>31);
}
extern "C" void measure(int n,const long long *p,const int *id,const float *x,const u *key,const int *flag,u *hash,double *qc,int mode){
 for(int i=0;i<n;++i){
  u a=0,b=0,c=0;double total=0,mit=0;int common=0,ng=0;
  for(auto j=p[i];j<p[i+1];++j){
   const int g=id[j];const double v=x[j];if(v<=0)continue;
   ng++;const double w=mode==1?expm1(v):v;total+=w;if(flag[g]&1)mit+=w;
   u h=mix(key[g]^mix((u)(v*8192+.5)));a+=h;if(flag[g]&2){b+=h;common++;}if(flag[g]&4)c+=h;
  }
  hash[3*i]=a;hash[3*i+1]=b;hash[3*i+2]=c;
  qc[4*i]=total;qc[4*i+1]=ng;qc[4*i+2]=mit/std::max(total,1e-8);qc[4*i+3]=common;
 }
}
extern "C" void norm(int n,const long long *p,float *x,const double *total,int mode){
 for(int i=0;i<n;++i){
  float scale=1e4/std::max(total[4*i],1e-8);float tab[32];
  for(int k=0;k<32;++k)tab[k]=log1pf(scale*k);
  for(auto j=p[i];j<p[i+1];++j){
   float v=x[j];if(mode==1)v=expm1f(v);
   x[j]=(mode==0&&v<32&&int(v)==v)?tab[int(v)]:log1pf(v*scale);
  }
 }
}
