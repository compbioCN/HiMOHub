// Study-local NumPy CSC blocks to one gene-by-profile dgCMatrix.
// The reverse check reconstructs the original gene order using sparse row offsets.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <algorithm>
#include <cstring>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
static void check(bool ok){ if(!ok)throw runtime_error("sparse block invariant failed"); }
template <typename T> struct vec {
    const T *a;
    void* base;
    size_t bytes;
    vec(const string& path, size_t n) {
        int fd = open(path.c_str(), O_RDONLY);
        if(fd<0)throw runtime_error("missing block");
        struct stat st; int err = fstat(fd,&st);
        bytes = 128+n*sizeof(T);
        if(err || bytes!=size_t(st.st_size)){close(fd);throw runtime_error("wrong block size");}
        base=mmap(NULL,bytes,PROT_READ,MAP_PRIVATE,fd,0);
        close(fd);
        if(base==MAP_FAILED)throw runtime_error("mmap failed");
        string h((char*)base,128);
        if(h.substr(1,5)!="NUMPY" || (unsigned char)h[8]!=118 ||
           h.find(is_same<T,float>::value?"'<f4'":"'<i4'")==string::npos){
            munmap(base,bytes);throw runtime_error("wrong NumPy header");
        }
        a=(const T*)((char*)base+128);
    }
    ~vec(){munmap(base,bytes);}
};
static void transfer(SEXP paths, SEXP n, SEXP nz, SEXP genes, int *p, int *i, double *x, bool verify) {
    int ng=Rf_length(genes);
    int row=0, offset=0;
    check(p[0]==0);
    for(int u=0;u<Rf_length(paths);++u){
        string d=CHAR(STRING_ELT(paths,u));
        int nr=INTEGER(n)[u],nnz=INTEGER(nz)[u];
        vec<int> ptr(d+"/ptr.npy",ng+1),idx(d+"/row.npy",nnz);
        vec<float> val(d+"/value.npy",nnz);
        const int *g=INTEGER(genes),*pp=ptr.a,*rr=idx.a;
        check(pp[0]==0 && pp[ng]==nnz && nr>0);
        vector<int> used(nr,0);
        if(!verify){
            for(int j=0;j<nnz;++j){int r=rr[j];check(unsigned(r)<unsigned(nr));used[r]++;}
            for(int c=0;c<nr;++c)p[row+c+1]=p[row+c]+used[c];
        }
        check(p[row+nr]==offset+nnz);
        copy(p+row,p+row+nr,used.begin());
        vector<int> at(pp,pp+ng);
        constexpr int slab=8192;
        for(int a=0;a<nr;a+=slab){
            int b=min(a+slab,nr);
            for(int k=0;k<ng;++k){
                int last=pp[k+1], t=at[k];
                check(t>=0 && last>=t && last<=nnz);
                if(t==last)continue;
                int gene=g[k];
                check(gene>=0);
                for(;t<last && rr[t]<b;++t){
                    int c=rr[t];
                    check(c>=a);
                    int pos=used[c]++;
                    check(pos<p[row+c+1]);
                    if(verify){ check(i[pos]==gene && x[pos]==double(val.a[t])); }
                    else {i[pos]=gene;x[pos]=val.a[t];}
                }
                at[k]=t;
            }
        }
        for(int c=0;c<nr;++c)check(used[c]==p[row+c+1]);
        row+=nr;offset+=nnz;
    }
}
extern "C" SEXP pack_rds(SEXP paths, SEXP n, SEXP nz, SEXP genes, SEXP slots, SEXP verify) {
    try{
        int total=0,count=0;
        check(Rf_length(n)==Rf_length(paths) && Rf_length(n)==Rf_length(nz));
        for(int j=0;j<Rf_length(n);++j){count+=INTEGER(n)[j];total+=INTEGER(nz)[j];}
        SEXP p=VECTOR_ELT(slots,0),i=VECTOR_ELT(slots,1),x=VECTOR_ELT(slots,2);
        check(Rf_length(p)==count+1 && Rf_length(i)==total && Rf_length(x)==total);
        transfer(paths,n,nz,genes,INTEGER(p),INTEGER(i),REAL(x),Rf_asLogical(verify));
    }catch(const exception& err){Rf_error("%s",err.what());}
    return R_NilValue;
}
