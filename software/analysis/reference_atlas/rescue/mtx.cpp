#include<cstdio>
#include<cstdlib>
#include<cstdint>
#include<cstring>
#include<string>
#include<cmath>
#include<zlib.h>
using namespace std;
struct M{int i,j,x;};
static M batch[1<<18];
int main(int argc,char**argv){
 gzFile f=gzopen(argv[1],"rb"); if(!f)return 2;gzbuffer(f,1<<20);
 FILE *o=fopen(argv[2],"wb");char l[2048];
 do {if(!gzgets(f,l,2047))return 10;}while(*l=='%'||*l=='\n');
 int nr=0,nc=0;long long n=0,t=0;
 if(sscanf(l,"%d%d%lld",&nr,&nc,&n)!=3)return 11;
 int k=0;
 while(gzgets(f,l,2047)){
  char*s=l;int i=0,j=0,x=0;
  while(*s==' '||*s=='\t')++s;
  if(!*s||*s=='\n')continue;
  while('0'<=*s&&*s<='9')i=i*10+*s++-'0';
  while(*s==' '||*s=='\t')++s;
  while('0'<=*s&&*s<='9')j=j*10+*s++-'0';
  if(i<1||j<1||i>nr||j>nc)return 12;
  while(*s==' '||*s=='\t')++s;
  char*q=s;
  while('0'<=*s&&*s<='9')x=x*10+*s++-'0';
  if(*s=='.'&&strncmp(s,".0000000e+00",12)==0)s+=12;
  else if(q==s || *s>32){s=q;double z=strtod(s,&s);if(q==s||!isfinite(z)||z<0||z>2e9||z!=floor(z))return 13;x=z;}
  if(*s>32 || x<0)return 14;
  batch[k++]={i-1,j-1,x};t++;if(k==(1<<18)){if(fwrite(batch,sizeof(M),k,o)!=k)return 15;k=0;}
 }
 if(fwrite(batch,sizeof(M),k,o)!=k)return 16;
 if(t!=n||fclose(o)||gzclose(f))return 17;
 printf("%d %d %lld\n",nr,nc,n);
}
