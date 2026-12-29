#include <zlib.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <stdexcept>
#include <iostream>
#include <fstream>
using namespace std;
unsigned long long number(char*& p) {
 while(*p==' '||*p=='\t')p++;
 unsigned long long u=0;
 if(*p<'0'||*p>'9')throw runtime_error("integer expected");
 while(*p>='0'&&*p<='9'){u=u*10+(*p-'0');p++;}
 return u;
}
int main(int argc,char**argv) {
 try {
 if(argc!=4)return 1;
 gzFile f=gzopen(argv[1],"rb");
 if(!f)return 2;
 gzbuffer(f,1048576);
 char s[4096];
 if(!gzgets(f,s,4096)||string(s).find("%%MatrixMarket matrix coordinate integer general")!=0) return 3;
 do {if(!gzgets(f,s,4096))return 4;} while(s[0]=='%');
 char*p=s;auto nr=number(p),nc=number(p),nz=number(p);
 if(nr!=stoull(argv[2])||nc!=strlen(argv[3]))return 5;
 vector<unsigned long long> a(nr),b(nr);
 unsigned long long ctr=0;
 while(gzgets(f,s,4096)){
    if(*s=='\n')continue;
    p=s; auto i=number(p),j=number(p),v=number(p);
    if(i<1||i>nr||j<1||j>nc||v>1000000000)return 6;
    if(argv[3][j-1]=='1')a[i-1]+=v;
    b[i-1]+=v;ctr++;
 }
 if(gzclose(f)!=Z_OK||ctr!=nz)return 7;
 fwrite(a.data(),sizeof(unsigned long long),nr,stdout);fwrite(b.data(),sizeof(unsigned long long),nr,stdout);
 }catch(exception&e){cerr<<e.what()<<"\n";return 8;}return 0;
}
