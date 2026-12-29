// Unit CSC columns with local row ids. All arrays are read-only inputs except for sum and positive.
#include <cstdint>
extern "C" void grouped(const int n, const int* p,const int* row,const float* val,const int* clusters,const int m, double* sum,int* positive){
 for(int j=0;j<n;j++){
  double* s=sum+((long long)j)*m;int* d=positive+((long long)j)*m;
  for (int b=p[j];b<p[j+1];b++){
   int k=clusters[row[b]];
   d[k]++;s[k]+=val[b];
  }
 }
}
extern "C" void scatter(const int n,const int* p,const int* row,const float* val,const int* hv,const int m,float* dest){
 for(int j=0;j<m;j++){
  int k=hv[j];
  for(int b=p[k];b<p[k+1];b++) dest[((long long)row[b])*m+j]=val[b];
 }
}
