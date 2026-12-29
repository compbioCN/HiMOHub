#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <vector>
#include <libdeflate.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <stdexcept>
using namespace std;
struct Stream{
 char *buf,*p,*end,*map;size_t size;int fd; bool gz;
 Stream(const char*path,long nnz){
  fd=open(path,O_RDONLY);if(fd<0)throw 1;
  struct stat st;fstat(fd,&st);size=st.st_size;
  map=(char*)mmap(0,size,PROT_READ,MAP_PRIVATE,fd,0);
  if(map==MAP_FAILED)throw 2;
  gz=(unsigned char)map[0]==0x1f;
  if(!gz){p=map;end=map+size;return;}
  size_t nmax=nnz*20+1048576;
  p=buf=(char*)malloc(nmax);end=p;
  auto d=libdeflate_alloc_decompressor();size_t taken=0;
  while(taken<size){
   size_t nin,nout;
   int err=libdeflate_gzip_decompress_ex(d,map+taken,size-taken,end,nmax-(end-buf),&nin,&nout);
   if(err){free(buf);libdeflate_free_decompressor(d);munmap(map,size);close(fd);throw 10+err;}
   taken+=nin;end+=nout;
  }
  libdeflate_free_decompressor(d);
 }
 ~Stream(){if(gz)free(buf);munmap(map,size);close(fd);}
 int get(){return p==end?-1:*p++;}
 int num(){int c=get(),x=0;while(c>=0&&c<=32)c=get();if(c<'0'||c>'9')throw 3;while(c>='0'&&c<='9'){if(x>200000000)throw 4;x=x*10+c-'0';c=get();}if(c>32)throw 5;return x;}
 void skip(){int c;while((c=get())>=0&&c!=10){}}
};
extern "C" int load(const char*path,int ng,int nb,int nnz,int nr,const int*mask,const int*bar,const int*indptr,int*indices,int*data){
 try{
  Stream s(path,nnz);
  while(s.get()=='%')s.skip();s.p--;
  if(s.num()!=ng||s.num()!=nb||s.num()!=nnz)throw 6;
  vector<int> cursor(indptr,indptr+nr);
  for(int i=0;i<nnz;i++){
   int r=s.num()-1,c=s.num()-1,v=s.num();
   if(r<0||c<0||r>=ng||c>=nb)throw 7;
   if(v==0||mask[r]<0||bar[c]<0)continue;
   int row=bar[c],k=cursor[row]++;
   if(k>=indptr[row+1])throw 8;
   indices[k]=mask[r]; data[k]=v;
  }
  int ch;while((ch=s.get())>=0)if(ch>32)throw 9;
  for(int j=0;j<nr;j++)if(cursor[j]!=indptr[j+1])throw 20;
  return 0;
 }catch(int n){return n;}
}
