// Prepare compressed HDF5 chunks. Slabs are float32 values and int32 row indices.
#include <cstring>
#include <cstdint>
#include <libdeflate.h>
extern "C" void collect(int start,int stop,const int* genes,int units,const int** ptr,const int** row,const float** val,const int* offset,const int64_t* lengths,int* rows,float* x){
 for(int g=start;g<stop;g++){
  int j=genes[g];int64_t k=lengths[g]-lengths[start];
  for(int i=0;i<units;i++){
   int a=ptr[i][j],b=ptr[i][j+1],o=offset[i];
   memcpy(x+k,val[i]+a,sizeof(float)*(b-a));
   for(int e=a;e<b;++e)rows[k+e-a]=o+row[i][e];
   k+=b-a;
  }
 }
}
extern "C" size_t encode(unsigned char* dst,const unsigned char* src,int n,int nbytes){
 unsigned char* tmp=new unsigned char[n*4];
 for(int j=0;j<4;++j){
  unsigned char* channel=tmp+n*j;
  for(int i=0;i<n;++i)channel[i]=src[i*4+j];
 }
 libdeflate_compressor* compressor=libdeflate_alloc_compressor(1);
 size_t length=libdeflate_zlib_compress(compressor,tmp,n*4,dst,nbytes);
 libdeflate_free_compressor(compressor);
 delete[]tmp;
 return length;
}
