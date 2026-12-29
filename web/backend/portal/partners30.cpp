// Per-unit sparse accumulation on a fixed profile selection. No cross-project pooling.
#include <cstdint>
#include <cmath>
#include <algorithm>
extern "C" int reduce30(int ng, int n, int64_t nz, const int64_t* p, const int32_t* ix,
   const float* v, const float* seed, const uint8_t* keep,const uint8_t* measured,double* out){
 double a=0,b=0,s=0,u=0;
 for(int j=0;j<n;j++)if(keep[j]){
   double x=seed[j];a++;b+=x;s+=x*x;u+=(x>0);
 }
 if(!a)return 0;
 for(int g=0;g<ng;g++){
  if(!measured[g])continue;
  if(p[g]<0 || p[g+1]<p[g] || p[g+1]>nz)return 1;
  double sy=0,syy=0,sxy=0,ny=0,nb=0;
  for(int64_t k=p[g];k<p[g+1];k++){
    int j=ix[k];if(j<0||j>=n)return 2;
    if(!keep[j])continue;
    double y=v[k],x=seed[j]; sy+=y; syy+=y*y; sxy+=x*y; ny+=(y>0);nb+=(x>0 && y>0);
  }
  auto r=out+g*9;
  r[0]+=a;r[1]+=b;r[2]+=s;r[3]+=u;r[4]+=sy;r[5]+=syy;r[6]+=sxy;r[7]+=ny;r[8]+=nb;
 }
 return 0;
}
