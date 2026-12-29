// Exact signed unweighted enrichment score from ranked genes and gene-set CSR.
// For rank r (one-based) of hit h in a set of size k,
// Dplus=(h*N-r*k)/(k*(N-k)) and Dminus=((r-1)*k-(h-1)*N)/(k*(N-k)).
#include <algorithm>
#include <vector>
#include <cmath>
extern "C" void enrich(int n,int nsets,const int *ranks,const int *ptr,const int *sets,int *k,float *es){
  std::vector<int> cnt(nsets,0),num(nsets,0);
  for(int r=0;r<n;r++){
    const int g=ranks[r];
    for(int i=ptr[g];i<ptr[g+1];++i) ++k[sets[i]];
  }
  for(int r=0;r<n;r++){
    const int g=ranks[r];
    for(int i=ptr[g];i<ptr[g+1];++i){
      const int s=sets[i],m=k[s];
      if(m<15 || m>500 || n < 2*m) continue;
      const int a=cnt[s]++*n-r*m,b=a+n-m;
      const int u=-a>b?a:b;
      if((std::abs(u)>std::abs(num[s]))||(std::abs(u)==std::abs(num[s])&&u>0)) num[s]=u;
    }
  }
  for(int i=0;i<nsets;++i) if(k[i]>0&&n>k[i]) es[i]=(float)num[i]/(k[i]*(n-k[i]));
}
