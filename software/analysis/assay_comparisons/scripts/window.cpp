#include <bits/stdc++.h>
#include <zlib.h>
using namespace std;
int main(int argc,char**argv){
 if(argc<4)return 2;
 ifstream f(argv[1],ios::binary);f.seekg(stoull(argv[2]));
 unsigned char h[30];f.read((char*)h,30);
 int start=30+h[26]+(h[27]<<8)+h[28]+(h[29]<<8);f.seekg(start-30,ios::cur);
 vector<unsigned char>d(32768),buf(1024*1024);
 z_stream z={};inflateInit2(&z,-15);int needed=atoi(argv[3]),tabs=0;bool first=true;int q=0;
 unsigned long j=start;
 do{
 f.read((char*)d.data(),d.size());z.next_in=d.data();z.avail_in=f.gcount();if(!z.avail_in)return 1;
 bool bad=false;
 do{
 z.next_out=buf.data();z.avail_out=buf.size();q=inflate(&z,Z_NO_FLUSH);if(q<0)return 3;
 char*beg=(char*)buf.data();char*end=beg+buf.size()-z.avail_out;
 for(char*p=beg;p<end;p++){
  if(*p=='\t')tabs++;
  if(*p=='\n'){if(tabs!=needed)bad=true;tabs=0;
  if(end-p>5&&memcmp(p+1,"ENSG",4))bad=true;
  }
 }
 }while(z.avail_in&&q!=Z_STREAM_END);
 if(bad)cout<<j<<" ";j+=d.size();
 }while(q!=Z_STREAM_END);
 cout<<"\n";return 0;
}
