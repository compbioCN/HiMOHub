#include<vector>
#include<cstdio>
#include<cstdint>
#include<algorithm>
#include<zlib.h>
#include<string>
#include<stdexcept>
#include<cstdlib>
using namespace std;
struct Stream {
 gzFile f; char b[65536]; int p=0,n=0;
 Stream(char* path){f=gzopen(path,"rb");if(!f)throw runtime_error("open");gzbuffer(f,1<<20);}
 int get(){ if(p>=n){n=gzread(f,b,sizeof(b));p=0;if(n<0)throw runtime_error("gzip"); if(n==0)return -1;}return b[p++]; }
 int num(){int c=get(),x=0;while(c>=0&&c<=32)c=get();if(c<'0'||c>'9')throw runtime_error("not_uint");while(c>='0'&&c<='9'){if(x>200000000)throw runtime_error("large_uint");x=x*10+c-'0';c=get();}if(c>32)throw runtime_error("noninteger");return x;}
 void skip(){int c;while((c=get())>=0&&c!=10){}}
};
int main(int argc,char** argv){try{
 Stream s(argv[1]);while(s.get()=='%')s.skip();s.p--;int n=s.num(),m=s.num(),l=s.num();
 if(n!=atoi(argv[2])||m!=atoi(argv[3])||l!=atoi(argv[4]))throw runtime_error("header");

 vector<int32_t> mask(n);if(fread(mask.data(),4,n,stdin)!=(size_t)n)throw runtime_error("mask");
 vector<int32_t> umi(m),mt(m),gn(m);
 vector<uint32_t> cc;vector<uint16_t> rr;vector<int32_t> vv;
 for(int i=0;i<l;i++){
 int r=s.num()-1,c=s.num()-1,v=s.num();
 if(r<0||c<0||r>=n||c>=m)throw runtime_error("range");
 int a=mask[r];if(!v||a==0)continue;
 if(v>2000000000-umi[c])throw runtime_error("overflow");umi[c]+=v;gn[c]++;if(a<0)mt[c]+=v;
 int gene=abs(a)-2;if(gene>=0){cc.push_back(c);rr.push_back(gene);vv.push_back(v);}
 }
 int ch;while((ch=s.get())>=0)if(ch>32)throw runtime_error("trailing"); if(gzclose(s.f)!=Z_OK)throw runtime_error("crc");
 vector<int32_t> rid(m,-1),id,U,M,G;
 for(int i=0;i<m;i++)if(umi[i]>=500&&gn[i]>=200&&5*mt[i]<=umi[i]){
 rid[i]=id.size();id.push_back(i);U.push_back(umi[i]);M.push_back(mt[i]);G.push_back(gn[i]);
 }
 vector<int32_t> ptr(id.size()+1);for(auto x:cc)if(rid[x]>=0)ptr[rid[x]+1]++;
 for(size_t j=1;j<ptr.size();j++)ptr[j]+=ptr[j-1];
 vector<int32_t> counter(ptr.begin(),ptr.end());
 vector<uint16_t> ix(ptr.back());vector<int32_t> data(ptr.back());
 for(size_t j=0;j<cc.size();j++){int32_t u=rid[cc[j]];if(u<0)continue;int k=counter[u]++;ix[k]=rr[j];data[k]=vv[j];}
 const int32_t header[2]={(int32_t)id.size(),ptr.back()};
 fwrite(header,4,2,stdout);
 for(auto buf:{&id,&U,&M,&G,&ptr}) fwrite(buf->data(),4,buf->size(),stdout);
 fwrite(ix.data(),2,ix.size(),stdout);fwrite(data.data(),4,data.size(),stdout);return 0;
 }catch(exception& e){fprintf(stderr,"%s",e.what());return 1;}}
