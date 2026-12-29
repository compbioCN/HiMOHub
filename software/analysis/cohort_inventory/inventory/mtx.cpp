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
 string mask;for(int i=0;i<n;i++)mask.push_back(getchar());
 vector<int> umi(m),mt(m),gn(m); vector<int64_t> profile(n);
 vector<uint32_t> rr(l),cc(l);vector<uint16_t> vv(l);
 for(int i=0;i<l;i++){
 int r=s.num()-1,c=s.num()-1,v=s.num();
 if(r<0||c<0||r>=n||c>=m||v>65535)throw runtime_error("range");
 if(!v||mask[r]=='0')continue;
 rr[i]=r;cc[i]=c;vv[i]=v;umi[c]+=v;gn[c]++; if(mask[r]=='2')mt[c]+=v;
 }
 int ch;while((ch=s.get())>=0)if(ch>32)throw runtime_error("trailing"); if(gzclose(s.f)!=Z_OK)throw runtime_error("crc");
 vector<bool> keep(m);int k=0;
 for(int i=0;i<m;i++){keep[i]=umi[i]>=500&&gn[i]>=200&&5*mt[i]<=umi[i];k+=keep[i];}
 for(int i=0;i<l;i++)if(keep[cc[i]])profile[rr[i]]+=vv[i];
 printf("%d",k);for(auto x:profile)printf(" %lld",(long long)x);puts("");return 0;
 }catch(exception& e){fprintf(stderr,"%s",e.what());return 1;}}
