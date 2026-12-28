// Is there a read containing two inward flanks even when a direct graph join fails?
// Signed endpoint indexes. Each input sequence points from inside its segment toward the tip.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <unordered_map>
#include <string>
#include <zlib.h>
using namespace std;
using W=uint64_t;
constexpr int K=19,N=3200;
constexpr W MASK=(W(1)<<(2*K))-1;
struct Tag{int tip,offset;};
static array<int,256> nt;
static array<char,1<<16> occupied;
static unordered_map<W,vector<Tag>> keys;
inline unsigned bucket(W u){return unsigned((u*11400714819323198485ULL)>>48);}
static bool readline(gzFile f,string& s){
 char buf[65536];s.clear();
 while(gzgets(f,buf,sizeof(buf))){s.append(buf);if(s.back()=='\n'){s.pop_back();return true;}}
 return false;
}
struct Call{int tip,center,n,span;};
static void cluster(const vector<pair<int,int>>& p,vector<Call>& calls,int tip){
 if(p.size()<5)return;
 for(size_t i=0;i<p.size();){
  size_t j=i+1;
  int l=p[i].second,r=l;
  while(j<p.size()&&p[j].first-p[i].first<125){l=min(l,p[j].second);r=max(r,p[j].second);++j;}
  if(j-i>=5&&r-l>400)calls.push_back({tip,p[(i+j)/2].first,int(j-i),r-l});
  i=j;
 }
}
int main(int argc,char**argv){
 if(argc!=4)return 1;
 nt.fill(-1);for(unsigned i=0;i<4;i++)nt[static_cast<unsigned>("ACGT"[i])]=i;
 ifstream f(argv[1]);int tip=0;string seq;
 while(f>>seq){
  if(seq.size()!=N||tip>=6)return 2;
  unordered_map<W,vector<Tag>> group;
  for(int i=0;i<N-K-125;i+=7){
   W x=0,y=0;int count[4]={};bool invalid=false;
   for(int j=0;j<K;j++){
    int t=nt[static_cast<unsigned char>(seq[i+j])];
    if(t<0){invalid=true;break;}
    ++count[t];x=(x<<2)|W(t);y|=W(3-t)<<(2*j);
   }
   if(invalid||*max_element(count,count+4)>11)continue;
   group[x].push_back({tip,N-i});group[y].push_back({tip+6,i+K-N});
  }
  for(const auto& e:group)if(e.second.size()==1){
   keys[e.first].push_back(e.second[0]);occupied[bucket(e.first)]=1;
  }
  ++tip;
 }
 if(tip!=6)return 3;
 gzFile file=gzopen(argv[2],"rb");if(!file)return 4;gzbuffer(file,1<<20);
 ios::sync_with_stdio(false);
 string line;vector<pair<int,int>> hits[12];vector<Call> incoming,outgoing;
 size_t reads=0,bases=0,windows=0;
 while(readline(file,line)){
  auto split=line.find('\t');if(split==string::npos)return 5;
  int id=stoi(line.substr(0,split)),length=int(line.size()-split-1);
  ++reads;bases+=length;if(length<1800)continue;
  const char* s=line.data()+split+1;
  for(auto& q:hits)q.clear();
  W word=0;int valid=0;
  for(int j=0;j<length;j++){
   int z=nt[static_cast<unsigned char>(s[j])];
   if(z<0){word=0;valid=0;continue;}
   word=((word<<2)|W(z))&MASK;
   if(++valid<K||!occupied[bucket(word)])continue;
   auto it=keys.find(word);if(it==keys.end())continue;
   for(const Tag& t:it->second){
    int pos=j+1-K+t.offset;
    if(pos>=350&&pos<=length-350)hits[t.tip].push_back({pos,t.offset});
   }
  }
  incoming.clear();outgoing.clear();
  for(int i=0;i<12;i++)if(hits[i].size()>=5){
   sort(hits[i].begin(),hits[i].end());
   cluster(hits[i],i<6?incoming:outgoing,i%6);
  }
  for(auto a:incoming)for(auto b:outgoing)if(abs(a.center-b.center)<=4500){
   int l=max(0,min(a.center,b.center)-3400),r=min(length,max(a.center,b.center)+3400);
   cout<<id<<'\t'<<length<<'\t'<<a.tip<<'\t'<<b.tip<<'\t'<<a.center<<'\t'<<b.center<<'\t'
       <<a.n<<'\t'<<b.n<<'\t'<<a.span<<'\t'<<b.span<<'\t'<<l<<'\t';
   cout.write(s+l,r-l);cout<<'\n';++windows;
  }
 }
 if(!line.empty()||!gzeof(file)||gzclose(file)!=Z_OK)return 6;
 ofstream out(argv[3]);out<<reads<<'\t'<<bases<<'\t'<<windows<<'\n';
 return cout.flush()&&out?0:7;
}
