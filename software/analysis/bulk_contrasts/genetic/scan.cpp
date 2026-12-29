#include <bits/stdc++.h>
#include <zlib.h>
using namespace std;
struct W{
 int c,l,h,pos=0; string gene,rs,ea,oa,beta,OR;
 long n=0,hits=0; double best=2;
};
static char line[524288];
static vector<int> bins[25][33000];
int main(int argc,char**argv){
 ifstream f(argv[1]);W w;vector<W> v;
 while(f>>w.c>>w.l>>w.h>>w.gene){
   for(int j=w.l/10000;j<=w.h/10000;++j)bins[w.c][j].push_back(v.size());v.push_back(w);}
 gzFile src=gzopen(argv[2],"rb");if(!src)return 2;gzbuffer(src,1048576);
 if(!gzgets(src,line,sizeof(line)))return 3;
 map<string,int> fields;int n=0;char* z=line;
 while(z)fields[strsep(&z,"\t\r\n")]=n++;
 bool old=fields.count("hm_chrom");
 auto col=[&](string k){return fields.count(k)?fields[k]:-1;};
 int C=col(old?"hm_chrom":"chromosome"),P=col(old?"hm_pos":"base_pair_location"),R=col(old?"hm_rsid":fields.count("rsid")?"rsid":"variant_id"),Q=col("p_value");
 string pref=old?"hm_":"";
 int E=col(pref+"effect_allele"),O=col(pref+"other_allele"),B=col(pref+"beta"),U=col(pref+"odds_ratio");
 if(min({C,P,Q})<0)return 4;
 int limit=max({C,P,Q,R,E,O,B,U});vector<char*> a(limit+1);
 long total=0,valid=0;
 while(gzgets(src,line,sizeof(line))){
  ++total;z=line;
  for(int i=0;i<=limit;i++){if(!z)return 5;a[i]=strsep(&z,"\t\r\n");}
  int c=*a[C]=='X'?23:*a[C]=='Y'?24:atoi(a[C]);int p=atoi(a[P]);
  if(c<1||c>24||p<=0||p>=320000000)continue;
  ++valid;
  for(int k:bins[c][p/10000]){
   auto &b=v[k];if(p<b.l||p>b.h)continue;
   char* end;double value=strtod(a[Q],&end);
   if(end==a[Q]||*end||!isfinite(value)||value<0||value>1)continue;
   ++b.n;if(value<5e-8)++b.hits;
   auto text=[&](int j)->string{return j<0||strlen(a[j])>120||strcmp(a[j],"NA")==0?"":a[j];};
   if(value<b.best){b.best=value;b.pos=p;b.rs=text(R);b.ea=text(E);b.oa=text(O);b.beta=text(B);b.OR=text(U);}
  }
 }
 int err;gzerror(src,&err);if(!gzeof(src)||err||gzclose(src)!=Z_OK)return 6;
 cout<<total<<"\t"<<valid<<"\n"<<setprecision(17);
 for(auto &b:v)if(b.n)cout<<b.gene<<"\t"<<b.c<<"\t"<<b.pos<<"\t"<<b.rs<<"\t"<<b.n<<"\t"<<b.hits<<"\t"<<b.best<<"\t"<<b.ea<<"\t"<<b.oa<<"\t"<<b.beta<<"\t"<<b.OR<<"\n";
}
