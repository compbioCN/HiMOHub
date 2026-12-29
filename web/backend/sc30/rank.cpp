// Compute one set of midranks for a gene and share it across all three groupings.
// Compiled: g++ -O3 -march=native -std=c++17 -fPIC -shared rank.cpp -o rank.so
#include <cmath>
#include <vector>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <array>
struct Item{ uint32_t x, ids; };
inline uint32_t number(float f){uint32_t y;memcpy(&y,&f,4);return y;}
static inline void add(double* dest,unsigned ids,int l,int s,double v){
 dest[ids & 1023]+=v;
 dest[l+((ids>>10)&1023)]+=v;
 dest[s+(ids>>20)]+=v;
}
extern "C" int sums(int a,int b,int units, const int** ptr, const int** row,const float** val,const int* offset,const int* nunit,const uint32_t* groups,int nmax,int l,int s,int nc,double* lin, double* rank, double* tau){
 std::vector<Item> v(nmax),t(nmax);
 for(int j=a;j<b;++j){
   int k=0;
   double* li=lin+(int64_t)j*nc;
   for(int i=0;i<units;++i){
     const int* r=row[i]; const float* x=val[i];
     const uint32_t *gr=groups+offset[i];
     int prev=-1;
     for(int e=ptr[i][j];e<ptr[i][j+1];++e){
       const float y=x[e]; const int r0=r[e];
       if(!(y>0.f && std::isfinite(y)) || r0<0 || r0>=nunit[i] || r0<=prev || k>=nmax) return j+1;
       prev=r0;
       unsigned tag=gr[r0];
       v[k++]={number(y),tag};
       add(li,tag,l,s,expm1(double(y)));
     }
   }
   if(!k)continue;
   Item* sorted=v.data();
   if(k<1600)std::sort(v.data(),v.data()+k,[](Item a,Item b){return a.x<b.x;});
   else{
     int f[3][2048]={};
     for (int q=0;q<k;++q) {
       unsigned x=v[q].x;++f[0][x&2047];++f[1][(x>>11)&2047];++f[2][x>>22];
     }
     Item* aux=t.data();
     for(int z=0;z<3;++z){
       int y=0;
       for(int q=0;q<(z==2?1024:2048);++q){int c=f[z][q];f[z][q]=y;y+=c;}
       for(int q=0;q<k;++q)aux[f[z][(sorted[q].x>>(11*z))&2047]++]=sorted[q];
       std::swap(sorted,aux);
     }
   }
   // Doubled midrank among positives. The caller adds the zero-tie correction.
   double* rr=rank+(int64_t)j*nc;
   for(int r=0;r<k;){
      int q=r+1;while(q<k && sorted[q].x==sorted[r].x)++q;
      double d=q-r;tau[j]+=d*d*d-d;
      for(int h=r;h<q;++h)add(rr,sorted[h].ids,l,s,r+q);
      r=q;
   }
 }
 return 0;
}
