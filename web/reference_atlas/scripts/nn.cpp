#include <iostream>
#include <hnswlib.h>
using namespace hnswlib;
struct Search{
 L2Space sp;HierarchicalNSW<float> nn;
 Search(int n,int d,int ef):sp(d),nn(&sp,n,12,65,194){nn.setEf(ef);}
};
extern "C" Search *build(int n,int d,const float*x,int ef){
 Search*p=new Search(n,d,ef);
 for(int i=0;i<n;i++)p->nn.addPoint(x+d*i,i);
 return p;
}
extern "C" void query(Search *p,int n,int d,int k,const float*x,int *out,float *dist){
 for(int i=0;i<n;i++){
  auto q=p->nn.searchKnn(x+d*i,k);
  for(int j=k-1;j>=0;j--){out[k*i+j]=(int)q.top().second;dist[k*i+j]=q.top().first;q.pop();}
 }
}
extern "C" void release(Search *p){delete p;}
