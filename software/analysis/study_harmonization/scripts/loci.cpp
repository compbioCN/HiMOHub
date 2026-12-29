#include<bits/stdc++.h>
#include<zlib.h>
using namespace std;
struct Locus{
 int c,a,b;string g;
 long n=0,h=0;double p=2;string rs="";int pos=-1;
};
int main(int argc,char**argv){
 if(argc!=3)return 2;
 ifstream ranges(argv[1]);vector<Locus> v;Locus x; static vector<int> bin[26][32000];
 while(ranges>>x.c>>x.a>>x.b>>x.g){
  for(int i=x.a/10000;i<=x.b/10000;i++)bin[x.c][i].push_back(v.size());
  v.push_back(x);
 }
 if(v.size()<90)return 2;
 gzFile f=gzopen(argv[2],"rb");if(!f)return 3;gzbuffer(f,1048576);
 static char s[131072];if(!gzgets(f,s,sizeof(s)))return 4;
 map<string,int> idx;char *z=s;int n=0;while(z){char* t=strsep(&z,"\t\r\n");idx[t]=n++;}
 bool old=idx.count("hm_chrom");string chr=old?"hm_chrom":"chromosome",loc=old?"hm_pos":"base_pair_location",rs=old?"hm_rsid":(idx.count("rsid")?"rsid":"variant_id");
 if(!idx.count(chr)||!idx.count(loc)||!idx.count("p_value"))return 5;
 int C=idx[chr],P=idx[loc],V=idx["p_value"],R=idx.count(rs)?idx[rs]:-1;
 long tot=0,valid=0,err=0;char *t[64];int nreq=max({C,P,R,V});
 while(gzgets(f,s,sizeof(s))){
  tot++;char*z=s;
  for(int i=0;i<=nreq;i++){if(!z)return 6;t[i]=strsep(&z,"\t\n");}
  int c=*t[C]=='X'?23:*t[C]=='Y'?24:atoi(t[C]);int p=atoi(t[P]);
  if(c<1||c>24||p<=0||p>=320000000)continue;valid++;
  if(bin[c][p/10000].empty())continue;
  for(int j:bin[c][p/10000]){
   auto &l=v[j]; if(p<l.a||p>l.b)continue;
   char* end;double d=strtod(t[V],&end);
   if(end==t[V]||(*end&&*end!='\r')||!isfinite(d)||d<0||d>1){err++;continue;}
   l.n++;if(d<5e-8)l.h++;
   if(d<l.p){l.p=d;l.pos=p;l.rs=R<0?"":t[R];if(l.rs.size()>120||l.rs=="NA")l.rs="";if(!l.rs.empty()&&l.rs.back()=='\r')l.rs.pop_back();}
  }
 }
 int e;gzerror(f,&e);if(!gzeof(f)||e||gzclose(f)!=Z_OK||tot==0)return 8;
 cout<<tot<<"\t"<<valid<<"\t"<<err<<"\t"<<chr<<"\n"<<setprecision(16);
 for(auto &l:v)if(l.n)cout<<l.g<<"\t"<<l.n<<"\t"<<l.h<<"\t"<<l.p<<"\t"<<l.pos<<"\t"<<l.rs<<"\n";
}
