#include <cstring>
#include <cstdlib>
#include <cstdint>
#include <zlib.h>
#include <cstdio>
extern "C" long windows(const char *path, int field,double* y,int* n){
 gzFile fp=gzopen(path,"rb"); if(!fp)return -1;gzbuffer(fp,1<<19);
 char b[32768];long ok=0;
 while(gzgets(fp,b,sizeof(b))){
 char *tok[14],*p=b; if(b[0]=='#')continue;int k=0;
 for(;k<14&&p;k++)tok[k]=strsep(&p,"\t\n");
 if(k<=field||k<3)continue;
 int h=0;if(strncmp(tok[0],"chr",3)&&!strncmp(tok[1],"chr",3)&&k>=4)h=1;
 p=tok[h];if(!strncmp(p,"chr",3))p+=3;int c=(!strcmp(p,"X")?23:(!strcmp(p,"Y")?24:atoi(p)));
 if(c<1||c>24||strchr(p,'_'))continue;
 long a=atol(tok[h+1]),z=atol(tok[h+2]);if(a<0||z<a||z>=260000000||(!field&&z==a))continue;
 long t=(c-1)*2600+(a+z)/200000;double score=field?atof(tok[field]):1.;
 if(field&&(score<0||score>100))continue;
 y[t]+=score;n[t]++;ok++;
 }
 int ret=gzclose(fp); return ret? -1:ok;
}
