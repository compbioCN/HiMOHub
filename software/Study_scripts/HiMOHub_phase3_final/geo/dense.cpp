// Stream an unquoted integer feature-by-cell matrix from standard input.
// Store its transpose as CSC components for memory-bounded ingestion.
#include <string>
#include <iostream>
#include <fstream>
#include <cstdint>
#include <stdexcept>
#include <climits>
using namespace std;
int main(int argc,char**argv) {
 if(argc!=3) return 2;
 ios::sync_with_stdio(false);cin.tie(nullptr);
 const string base=argv[1]; int n=stoi(argv[2]);string s;getline(cin,s);
 ofstream values(base+".val",ios::binary),ix(base+".ix",ios::binary),sizes(base+".ptr",ios::binary),features(base+".gene");
 int32_t entries=0;sizes.write((char*)&entries,4);
 while(getline(cin,s)){
  if(s.size()&&s.back()=='\r')s.pop_back();
  auto pos=s.find_first_of(" ,\t");
  if(pos==string::npos||!pos)return 3;
  features<<s.substr(0,pos)<<'\n';int32_t col=0;
  for(++pos;pos<s.size();++pos){
   if(s[pos]<'0'||s[pos]>'9')return 4;
   int64_t v=0;
   while(pos<s.size()&&s[pos]>='0'&&s[pos]<='9'){
    v=v*10+s[pos++]-'0';if(v>INT_MAX)return 5;
   }
   if(pos<s.size()&&s[pos]!=','&&s[pos]!=32&&s[pos]!=9)return 6;
   if(v){int32_t val=v;if(entries>=INT_MAX)return 7;
    values.write((char*)&val,4);ix.write((char*)&col,4);entries++;
   }
   ++col;
  }
  if(col!=n)return 8;
  sizes.write((char*)&entries,4);
 }
 if(!values||!ix||!features||!sizes)return 9;
 return 0;
}
