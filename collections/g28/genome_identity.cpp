// Read the raw lengths or selected quality vectors of public single-end SRA entries.
// Column layout is validated in genome_identity.py. Never extract names.
#include <vdb/manager.h>
#include <vdb/database.h>
#include <vdb/table.h>
#include <vdb/cursor.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cinttypes>
#define CK(f) do {rc_t z=(f);if(z){fprintf(stderr,"failure at line %d rc %08x\n",__LINE__,z);return 1;}}while(0)
int main(int argc,char**argv){
 if(argc<3)return 2;
 const VDBManager *mgr=nullptr;const VDatabase *db=nullptr;const VTable *t=nullptr;const VCursor *c=nullptr;
 CK(VDBManagerMakeRead(&mgr,nullptr));CK(VDBManagerOpenDBRead(mgr,&db,nullptr,"%s",argv[1]));
 CK(VDatabaseOpenTableRead(db,&t,"SEQUENCE"));CK(VTableCreateCursorRead(t,&c));
 bool lens=strcmp(argv[2],"length")==0;
 bool seq=strcmp(argv[2],"seq")==0;
 uint32_t col=0;
 CK(VCursorAddColumn(c,&col,"%s",lens?"READ_LEN":seq?"(INSDC:dna:text)READ":"(INSDC:quality:phred)QUALITY"));
 CK(VCursorOpen(c));
 int64_t first;uint64_t n;
 CK(VCursorIdRange(c,col,&first,&n));
 if(first!=1||!n||(!lens&&argc<4))return 3;
 const uint64_t lim=lens?n:argc-3;
 for(uint64_t j=0;j<lim;++j){
  int64_t i=lens?j+1:strtoll(argv[3+j],nullptr,10);if(i<1||(uint64_t)i>n)return 4;
  uint32_t width=0,off=0,len=0;const void *p=nullptr;
  CK(VCursorCellDataDirect(c,i,col,&width,&p,&off,&len));
  if(!p||off||!len||width!=(lens?32:8)||(lens&&len!=1)){
   fprintf(stderr,"column at %" PRId64 ", width=%u offset=%u count=%u\n",i,width,off,len);return 5;}
  if(!lens&&fwrite(&len,4,1,stdout)!=1)return 6;
  if(fwrite(p,width/8,len,stdout)!=len)return 7;
 }
 CK(VCursorRelease(c));CK(VTableRelease(t));CK(VDatabaseRelease(db));CK(VDBManagerRelease(mgr));
 return fflush(stdout)==0?0:8;
}
