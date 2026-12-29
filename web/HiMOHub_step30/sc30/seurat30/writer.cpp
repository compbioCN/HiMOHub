// Serialize through R's native v3 API to standard concatenated gzip members.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <libdeflate.h>
#include <cstdio>
#include <cstring>
#include <algorithm>
#include <vector>
#include <stdexcept>
class Writer {
    static constexpr size_t block=4U*1024U*1024U;
    FILE *fp;
    libdeflate_compressor *c;
    std::vector<unsigned char> input, output;
    size_t n=0;
public:
    Writer(const char *path):fp(fopen(path,"wb")),c(libdeflate_alloc_compressor(1)),input(block),output(block+65536){
        if(!fp||!c)throw std::runtime_error("RDS stream creation failed");
    }
    ~Writer(){if(fp)fclose(fp);if(c)libdeflate_free_compressor(c);}
    void flush(){
        if(!n)return;
        size_t out=libdeflate_gzip_compress(c,input.data(),n,output.data(),output.size());
        if(!out || fwrite(output.data(),1,out,fp)!=out)throw std::runtime_error("gzip write error");
        n=0;
    }
    void done(){
        flush();int ok=fclose(fp);fp=nullptr;
        if(ok!=0)throw std::runtime_error("RDS output not complete");
    }
    void send(const unsigned char *s,size_t left){
        while(left){
            size_t k=std::min(left,block-n);
            memcpy(input.data()+n,s,k);s+=k;left-=k;n+=k;
            if(n==block)flush();
        }
    }
};
static void put_char(R_outpstream_t s,int c){
    unsigned char b=c;
    static_cast<Writer*>(s->data)->send(&b,1);
}
static void put_bytes(R_outpstream_t s,void *b,int n){
    static_cast<Writer*>(s->data)->send((unsigned char*)b,n);
}
extern "C" SEXP rds_write(SEXP x, SEXP name){
    try{
        Writer w(CHAR(STRING_ELT(name,0)));
        R_outpstream_st stream;
        R_InitOutPStream(&stream,&w,R_pstream_binary_format,3,put_char,put_bytes,NULL,R_NilValue);
        R_Serialize(x,&stream);
        w.done();
    }catch(const std::exception& e){Rf_error("%s",e.what());}
    return R_NilValue;
}
