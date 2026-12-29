#include <cstdint>
extern "C" void add_map(int n, int start, int stride, const int* bin, const int* p, const int* row, const float* x, float* out, int* hits){
 for(int a=0;a<n;++a){
  int j=a+start; float* u=out+a*stride;int* h=hits+a*stride;
  for(int k=p[j];k<p[j+1];++k){int b=bin[row[k]];u[b]+=x[k];h[b]++;}
 }
}
