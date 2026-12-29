// Match entire archived, human-only microarray identifiers to released cDNA transcripts.
#include <bits/stdc++.h>
using namespace std;
const int K=12;
int nt(char b){return b=='A'?0:b=='C'?1:b=='G'?2:b=='T'?3:-1;}
struct Key {string probe, seq; char orient;};
static bitset<(1<<(2*K))> prefix;
static unordered_map<int,vector<Key>> sets;
int main(int argc,char**argv) {
    if(argc!=2) return 2;
    ifstream f(argv[1]); string name,s;
    while (f>>name>>s) {
        if (s.size()!=60||s.find_first_not_of("ACGT")!=string::npos) continue;
        for(char o: string("+-")){
            int key=0;
            for(int j=0;j<K;j++) key=key*4+nt(s[j]);
            sets[key].push_back(Key{name,s,o}); prefix[key]=true;
            reverse(s.begin(),s.end());
            for(auto&b:s)b="TGCA"[nt(b)];
        }
    }
    string line,id;
    s.clear();
    auto match=[&](){
        int key=0,l=0;
        for (int i=0;i<(int)s.size()-59+K-1;i++){
            int val=nt(s[i]);if(val==-1){key=l=0;continue;}
            key=((key<<2)+val)&((1<<(2*K))-1);
            if(++l<K||!prefix[key]) continue;
            for(auto&t:sets.at(key)) if(!s.compare(i-K+1,60,t.seq)) cout<<t.probe<<'\t'<<t.orient<<'\t'<<id<<'\n';
        }
    };
    while(getline(cin,line)){
        if(line[0]=='>'){match();id=line.substr(1);s.clear();}
        else s+=line;
    }
    match();
}
