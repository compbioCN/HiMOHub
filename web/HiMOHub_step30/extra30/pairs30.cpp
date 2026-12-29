#include <algorithm>
#include <vector>
#include <cmath>
#include <numeric>
struct Edge {
 int row;
 double v;
};
extern "C" int cci(int pairs,int m,const float *L,const float *R,const unsigned char *mL,const unsigned char *mR,const long long *ptr,const int *tested,int *indices,int *n,float *p,float *q){
 std::vector<int> l,r;
 std::vector<long long> pos(ptr,ptr+m*m);
 std::vector<Edge> self,other;
 for(int k=0;k<pairs;k++){
  l.clear();r.clear();self.clear();other.clear();
  int nl=0,nr=0,shared=0;
  for(int a=0;a<m;a++){
   int t=k*m+a;
   if(L[t]>0) l.push_back(a);
   if(R[t]>0) r.push_back(a);
   nl+=mL[t];nr+=mR[t];shared+=mL[t]*mR[t];
  }
  for(int a:l)for(int b:r){
   double v=double(L[k*m+a])*R[k*m+b];
   (a==b?self:other).push_back({a*m+b,v});
  }
  auto assign=[&](std::vector<Edge>& z,int total){
   if(z.empty())return;
   std::sort(z.begin(),z.end(),[](const Edge&a,const Edge&b){return a.v>b.v;});
   int top=0;
   for(int i=0;i<(int)z.size();i++){
    while(top<int(z.size())&&z[top].v>=z[i].v)++top;
    long long j=pos[z[i].row]++;
    indices[j]=k;n[j]=total;p[j]=double(top)/total;
   }
  };
  assign(self,shared);assign(other,nl*nr-shared);
 }
 std::vector<long long> idx;
 for(int t=0;t<m*m;t++){
  if(pos[t]!=ptr[t+1])return 1;
  idx.resize(ptr[t+1]-ptr[t]);std::iota(idx.begin(),idx.end(),ptr[t]);
  std::sort(idx.begin(),idx.end(),[&](long long a,long long b){return p[a]<p[b];});
  double floor=1.;
  for(int i=int(idx.size())-1;i>=0;i--){
   floor=std::min(floor,double(p[idx[i]])*tested[t]/(i+1));
   q[idx[i]]=floor;
  }
 }
 return 0;
}
