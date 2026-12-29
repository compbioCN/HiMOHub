#include <cstdio>
#include <cstdint>
#include <zlib.h>
#include <string>
#include <vector>
#include <map>
#include <algorithm>
#include <cstdlib>
using namespace std;
int main(int argc,char **argv){
 if(argc!=3)return 1;
 gzFile f=gzopen(argv[1],"rb"); if(!f)return 2;
 gzbuffer(f,1<<19);
 map<string,pair<vector<uint32_t>,vector<uint32_t>>> tracks;
 static char buf[1<<20];
 while(gzgets(f,buf,sizeof(buf))){
  char* end=buf;while(*end && *end!='\t'&& *end!=' ')++end;
  if(!*end||end-buf>200||buf[0]=='#')continue;
  string c(buf,end);
  char*q,*r;unsigned long a=strtoul(end,&q,10),b=strtoul(q,&r,10);
  if(q!=end&&r!=q&&a==b&&a<UINT32_MAX)++b; if(q==end||r==q||b<=a||b>UINT32_MAX)continue;
  auto &v=tracks[c];v.first.push_back(a);v.second.push_back(b);
 }
 if(gzclose(f)!=Z_OK)return 4;
 FILE*g=fopen(argv[2],"wb");if(!g)return 5;
 unsigned long i=0;
 for(auto &it:tracks){
  auto &v=it.second;size_t n=v.first.size();
  printf("%s\t%lu\t%zu\n",it.first.c_str(),i,n);
  for(auto *w:{&v.first,&v.second}){
   if(!is_sorted(w->begin(),w->end()))sort(w->begin(),w->end());
   if(fwrite(w->data(),4,n,g)!=n)return 6;
  }
  i+=2*n;
 }
 return fclose(g);
}
