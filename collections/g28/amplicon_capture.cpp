// Anonymous public long-read sequence selection using the NCBI VDB library.
// Local public cell line screen. Keep a 1-based run-local spot index for checks.
#include <vdb/manager.h>
#include <vdb/database.h>
#include <vdb/table.h>
#include <vdb/cursor.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <unordered_set>
#include <string>
#include <algorithm>
#include <fstream>
#include <array>
#include <cinttypes>
#define CK(f) do {rc_t z=(f);if(z){fprintf(stderr,"failure at line %d rc %08x\n",__LINE__,z);return 1;}}while(0)
using U=uint64_t;
using namespace std;
static constexpr unsigned K=27;
static constexpr U mask=(U(1)<<(K*2))-1;
static array<int,256> nt;
static unordered_set<U> keys;
static array<uint8_t,1<<18> have;
inline unsigned bucket(U x){return unsigned(x*11400714819323198485ULL>>46);}
static bool capture(const unsigned char *p,size_t n){
 U word=0;unsigned valid=0;
 for(size_t j=0;j<n;j++){
  int b=nt[p[j]];if(b<0){word=0;valid=0;continue;}
  word=((word<<2)|U(b))&mask;
  if(++valid>=K&&have[bucket(word)]&&keys.count(word))return true;
 }
 return false;
}
int main(int argc,char**argv){
 if(argc!=6)return 2;
 nt.fill(-1);for(int j=0;j<4;j++)nt[unsigned("ACGT"[j])]=j;
 ifstream f(argv[2]);string s;
 while(f>>s){
  if(s.size()!=K)return 3;
  U x=0,y=0;
  for(unsigned j=0;j<K;j++){
   int b=nt[(unsigned char)s[j]];if(b<0)return 4;
   x=(x<<2)|U(b);y|=(U(3-b)<<(2*j));
  }
  for(U t:{x,y}){keys.insert(t);have[bucket(t)]=1;}
 }
 if(!f.eof()||keys.empty())return 5;
 const VDBManager *mgr=nullptr;const VDatabase *db=nullptr;const VTable *t=nullptr;const VCursor *c=nullptr;
 CK(VDBManagerMakeRead(&mgr,nullptr));
 CK(VDBManagerOpenDBRead(mgr,&db,nullptr,"%s",argv[1]));
 CK(VDatabaseOpenTableRead(db,&t,"SEQUENCE"));
 CK(VTableCreateCursorRead(t,&c));uint32_t col=0;
 CK(VCursorAddColumn(c,&col,"(INSDC:dna:text)READ"));
 CK(VCursorOpen(c));int64_t a=0;uint64_t n;
 CK(VCursorIdRange(c,col,&a,&n));
 int64_t from=atoll(argv[3]),end=atoll(argv[4]); // inclusive
 if(a!=1||from<a||end<from||end>=(int64_t)(a+n))return 6;
 uint64_t nr=0,ntot=0,nk=0,nkb=0;array<uint64_t,6> bins{};
 for(int64_t i=from;i<=end;i++){
  const void *p=nullptr;uint32_t len=0,width=0,off=0;
  CK(VCursorCellDataDirect(c,i,col,&width,&p,&off,&len));
  if(!p||width!=8||off||!len){fprintf(stderr,"row %" PRId64 " len %u width %u offset %u\n",i,len,width,off);return 7;}
  nr++;ntot+=len;bins[len<100?0:len<250?1:len<500?2:len<1000?3:len<2000?4:5]++;
  if(capture((const unsigned char*)p,len)){nk++;nkb+=len;if(printf("%" PRId64 "\t",i)<0||fwrite(p,1,len,stdout)!=len||fputc(10,stdout)<0)return 8;}
 }
 if(fflush(stdout))return 9;
 CK(VCursorRelease(c));CK(VTableRelease(t));CK(VDatabaseRelease(db));CK(VDBManagerRelease(mgr));
 ofstream stats(argv[5]);stats<<nr<<'\t'<<ntot<<'\t'<<nk<<'\t'<<nkb<<'\t'<<keys.size()<<'\t'<<n;
 for(auto j:bins)stats<<'\t'<<j;
 stats<<endl;stats.close();return stats.good()?0:10;
}
