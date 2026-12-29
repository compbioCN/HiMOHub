#include <bits/stdc++.h>
#include <libdeflate.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/prctl.h>
using namespace std;
struct Peak{long n=0;double p=2;string row;};
int main(int ac,char**av){
 prctl(41,1,0,0,0);if(ac!=7)return 1;
 int f=open(av[1],O_RDONLY);if(f<0)return 2;
 const unsigned long long off=stoull(av[2]),len=stoull(av[3]),outlen=stoull(av[4]);
 auto in=make_unique<unsigned char[]>(len+1024);auto out=make_unique<char[]>(outlen+1);
 auto hdr=pread(f,in.get(),512,off);if(hdr<512||memcmp(in.get(),"PK\003\004",4))return 3;
 int j=30+in[26]+in[27]*256+in[28]+in[29]*256;string name((char*)in.get()+30,in[26]+in[27]*256);if(j>=512||name!=av[6])return 4;
 size_t rd=0;while(rd<len){auto n=pread(f,in.get()+rd,len-rd,off+j+rd);if(n<1)return 5;rd+=n;}
 close(f);
 auto dec=libdeflate_alloc_decompressor();size_t got=0;
 if(libdeflate_deflate_decompress(dec,in.get(),len,out.get(),outlen,&got)||got!=outlen||libdeflate_crc32(0,out.get(),got)!=stoul(av[5]))return 6;
 libdeflate_free_decompressor(dec);
 bool interaction=name.find("cis_inter")!=string::npos;int field=interaction?12:6;
 char*p=out.get(),*end=p+got;char *head=strsep(&p,"\n");
 if(!head||string(head).find(interaction?"pval_gi":"pval_nominal")==string::npos)return 7;
 map<string,Peak> peaks;string last;Peak*entry=nullptr;long count=0,bad=0;
 while(p&&p<end){
  char*line=strsep(&p,"\n");char*tab=strchr(line,'\t');if(!tab)return 8;
  if(!entry||size_t(tab-line)!=last.size()||memcmp(line,last.data(),tab-line)){last.assign(line,tab-line);entry=&peaks[last];}
  char*a=tab;for(int i=1;i<field;i++){a=strchr(a+1,'\t');if(!a)return 9;}
  char*ep;double val=strtod(a+1,&ep);
  count++;if(ep==a+1||*ep!='\t'||!isfinite(val)||val<0||val>1){bad++;continue;}
  entry->n++;if(val<entry->p){entry->p=val;entry->row=line;}
 }
 cout<<count<<"\t"<<bad<<"\t"<<peaks.size()<<"\n"<<"n\t"<<head<<"\n";
 for(auto& q:peaks)if(q.second.n)cout<<q.second.n<<"\t"<<q.second.row<<"\n";
}
