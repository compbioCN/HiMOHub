#include <algorithm>
extern "C" void scores(int nsets,int nprofiles,int off,const int *ptr,const int *row,const float *values,const int *setptr,const int *genes,float *out){
 for(int j=0;j<nsets;j++){
  float *z=out+(long long)j*nprofiles+off;
  for(int k=setptr[j];k<setptr[j+1];k++){
   int g=genes[k];
   for(int i=ptr[g];i<ptr[g+1];i++) z[row[i]]+=values[i];
  }
 }
}
