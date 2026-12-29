#include <iostream>
#include <fstream>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>
#include <cassert>
#include <cstring>
using namespace std;
int main(int argc,char**argv) {
 ios::sync_with_stdio(false);cin.tie(nullptr);
 string base(argv[1]),line; int tok=atoi(argv[2]);
 ofstream vi(base+".val",ios::binary),ix(base+".ix",ios::binary),fv(base+".gene"),ptr(base+".ptr",ios::binary);
 getline(cin,line);int nmax=-1;int64_t n=0;ptr.write((char*)&n,8);
 while(getline(cin,line)){
  if(line.empty())continue;
  if(line.back()=='\r')line.pop_back();
  size_t split=line.find(char(tok)); if(split==string::npos||!split)return 3;
  string gn=line.substr(0,split);fv<<gn<<"\n";
  if(!gn.empty()&&gn[0]=='"'&&gn.back()!='"')return 4;
  char *p=line.data()+split+1,*end=line.data()+line.size();
  int col=0;
  while(p<end){
   if(*p=='"')p++;
   if(*p=='0'&& (p[1]==tok||p[1]==0||p[1]=='"'))p++;
   else{
    char*nn=nullptr;float x=strtof(p,&nn);if(nn==p||!isfinite(x)||x<0)return 5;
    if(x>0){vi.write((char*)&x,4);ix.write((char*)&col,4);n++;}
    p=nn;
   }
   if(*p=='"')p++;
   if(p<end&&*p!=tok)return 6;
   p++;col++;
  }
  if(nmax<0)nmax=col;
  if(col!=nmax)return 7;
  ptr.write((char*)&n,8);
 }
 if(!vi||!ix||!fv||!ptr)return 8;
 cout<<nmax<<' '<<n<<'\n';
}
