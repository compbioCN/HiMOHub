#include <cctype>
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <zlib.h>
#include <cstdio>
int chr(char *p){
 if(!strncmp(p,"chr",3))p+=3;
 if(!strcmp(p,"X"))return 23;if(!strcmp(p,"Y"))return 24;
 if(strchr(p,'_'))return 0;return atoi(p);
}
extern "C" int avg(const char *path,int id,double* y,int* n){
 gzFile fp=gzopen(path,"rb");if(!fp)return -1;gzbuffer(fp,1<<20);char s[16384];int c=0,ok=0;
 while(gzgets(fp,s,sizeof s)){
 char *p=s;int pos;double v;
 if(id==1935||id==1943){
 if(!strncmp(s,"variableStep",12)){p=strstr(s,"chrom=")+6;strsep(&p," \t\r\n");c=chr(strstr(s,"chrom=")+6);continue;}
 if(!isdigit((unsigned char)*p))continue;
 pos=strtol(s,&p,10)-1;v=strtod(p,0);
 }else{
 char *q[10];int k=0;
 for(;k<10&&p;++k)q[k]=strsep(&p,"\t\n");
 if(k<4)continue;c=chr(q[0]);pos=atoi(q[1]);
 if(id==1854){if(k<10||strcmp(q[4],"PASS")||strcmp(q[8],"CG"))continue;v=atoi(q[5]);}
 else if(id==1945){int a=atoi(q[2]),b=atoi(q[3]);if(a+b==0)continue;v=(double)a/(a+b);}
 else v=atof(q[3]);
 }
 if(c<1||c>24||pos<0||pos>=260000000||!std::isfinite(v))continue;
 int j=(c-1)*2600+pos/100000;y[j]+=v;n[j]++;ok++;
 }
 return gzclose(fp)?-1:ok;
}
