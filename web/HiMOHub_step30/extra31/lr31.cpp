#include <cstdio>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
extern "C" int collect(int k,int blocks,int n,int d,int offset,const int* genes,const int* ptr,const int* row,const float* val,const int* index,int* out){
 for(int j=0;j<k;j++){
  int g=genes[j];
  for(int t=ptr[g];t<ptr[g+1];t++){
   if(val[t]<=0)continue;
   int x=row[t]+offset;
   if(x<0 || x>=n)return 1;
   for(int m=0;m<blocks;m++){
    int z=index[m*n+x];
    if(z<0)continue;
    if(z>=d)return 2;
    out[z*k+j]++;
   }
  }
 }
 return 0;
}
// Signed group specificity. Tests are the intersection of one-sided detection tests
// on every subunit of the ligand and the receptor, in their assigned populations.
extern "C" int adjust(int k,int m,const float* L,const float* R,const double* P,const double* U,const long long* ptr,const int* ntests,int* ids,double* p,double* q,int* count){
 std::vector<long long> starts(ptr,ptr+m*m),ix;
 std::vector<int>left,right;
 for(int j=0;j<k;j++){
  left.clear();right.clear();
  for(int a=0;a<m;a++){
   if(L[j*m+a]>0)left.push_back(a);
   if(R[j*m+a]>0)right.push_back(a);
  }
  for(int a:left)for(int b:right){
    int ab=a*m+b;
    auto spot=starts[ab]++;
    if(spot>=ptr[ab+1])return 1;
    ids[spot]=j;
    double x=P[j*m+a],y=U[j*m+b];
    if(std::isfinite(x)&&std::isfinite(y))p[spot]=std::max(x,y);
  }
 }
 for(int t=0;t<m*m;t++){
  if(starts[t]!=ptr[t+1])return 2;
  ix.clear();
  for(auto a=ptr[t];a<ptr[t+1];a++)if(std::isfinite(p[a]))ix.push_back(a);
  if((int)ix.size()>ntests[t])return 3;
  std::sort(ix.begin(),ix.end(),[&](long long a,long long b){return p[a]<p[b];});
  double z=1.;
  for(int i=(int)ix.size()-1;i>=0;i--){
   z=std::min(z,ntests[t]*p[ix[i]]/(i+1));
   q[ix[i]]=z;
   if(z<.05)count[t]++;
  }
 }
 return 0;
}
