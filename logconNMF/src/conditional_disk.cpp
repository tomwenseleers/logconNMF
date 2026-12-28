// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <cstdio>
#include <map>
#include <exception>
#include <filesystem>
#include <set>
#include <string>
#include <numeric>
#include <memory>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "count_profile.h"
#include "spectral_coordinate.h"

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <winioctl.h>
#include <io.h>

// Repeated partial writes to NTFS-compressed time tiles require recompression.
// This handle refers to a new, empty scratch file owned by the current fit.
// If the volume cannot change compression the ordinary I/O path still works.
static void prepare_scratch(FILE *file) {
    HANDLE handle = reinterpret_cast<HANDLE>(_get_osfhandle(_fileno(file)));
    BY_HANDLE_FILE_INFORMATION info;
    if (!GetFileInformationByHandle(handle, &info) ||
        !(info.dwFileAttributes & FILE_ATTRIBUTE_COMPRESSED)) return;
    USHORT compression = COMPRESSION_FORMAT_NONE;
    DWORD returned = 0;
    DeviceIoControl(handle, FSCTL_SET_COMPRESSION, &compression, sizeof(compression),
                    nullptr, 0, &returned, nullptr);
}
#endif
using namespace Rcpp;
using logcon_counts::Vec;
using logcon_counts::Window;

// Time tiles are contiguous. Within each tile ions are column-major so a
// spectrum sweep can also read just one ion stripe without reading other ions.
// Each OpenMP iteration owns a sample (or an ion). Propagate file and allocation
// failures on the calling R thread, after all workers have left the parallel region.
template<class Function>
static void parallel_blocks(int count, int threads, Function update) {
    if (threads < 1) Rcpp::stop("Invalid thread count");
    std::vector<std::exception_ptr> errors(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(threads) if(threads > 1 && count > 1)
#endif
    for (int i=0; i<count; ++i) {
        try { update(i); }
        catch (...) { errors[i]=std::current_exception(); }
    }
    for (const auto &error : errors) if (error) std::rethrow_exception(error);
}

struct Tiles;
namespace {
std::map<std::string,std::set<Tiles*>> open_tiles;
}
struct Tiles {
    FILE *file;
    std::string filename, directory;
    int n, m, rows, cached = -1;
    bool dirty = false, transient = false, closed = false;
    bool read_only;
    Vec cache;
    // A view of a temporary file still has a file backing. The system can
    // evict pages from the working set, including between alternating passes.
    double* mapped=nullptr;
#ifdef _WIN32
    HANDLE streamed=nullptr;
#endif
    Tiles(std::string path, int n_, int m_, int rows_, bool create, const std::string &owner="", bool stream=false):
        file(nullptr),filename(path),n(n_), m(m_), rows(rows_),read_only(!create) {
        if (n < 1 || m < 1 || rows < 1) stop("Invalid tile dimensions");
        directory=path.substr(0,path.find_last_of("/\\\\"));
#ifdef _WIN32
        if (read_only) directory=owner;
        // Scratch files are disposable. Let Windows defer writing dirty pages
        // until the system needs the memory for something else.
        file=_wfopen(std::filesystem::u8path(path).c_str(),create ? L"w+bT" : L"rb");
#else
        file=std::fopen(path.c_str(),create ? "w+b" : "r+b");
#endif
        if (!file) stop("Cannot open tile store: %s", path);
#ifdef _WIN32
        if (create) prepare_scratch(file);
        // Keep the existing tiled path if mapping is unavailable or disabled.
        SEXP option = Rf_GetOption1(Rf_install("logconNMF.map"));
        if (sizeof(void*)>=8 &&
            (Rf_isNull(option) || Rf_asLogical(option)==TRUE)) {
            const unsigned long long bytes = (unsigned long long)n*m*sizeof(double);
            HANDLE h = reinterpret_cast<HANDLE>(_get_osfhandle(_fileno(file)));
            HANDLE view = CreateFileMappingW(h, nullptr, read_only ? PAGE_READONLY : PAGE_READWRITE,
                                            DWORD(bytes>>32), DWORD(bytes), nullptr);
            if (view) {
                mapped = static_cast<double*>(MapViewOfFile(view, read_only ? FILE_MAP_READ : FILE_MAP_WRITE, 0, 0, 0));
                if (stream && read_only && mapped) streamed = view;
                else CloseHandle(view);
            }
        }
#endif
        // The view holds the backing file open independently of stdio.
        // On the tiled path, bound the number of persistent streams too.
        transient = open_tiles[directory].size() >= 128;
        if (mapped) { std::fclose(file); file=nullptr; }
        open_tiles[directory].insert(this);
    }
    void close() noexcept {
        if (closed) return;
        closed=true;
#ifdef _WIN32
        if (mapped) { UnmapViewOfFile(mapped); mapped=nullptr; }
        if (streamed) { CloseHandle(streamed); streamed=nullptr; }
#endif
        if (file) std::fclose(file);
        file=nullptr;
        std::error_code error;
        if (!read_only) std::filesystem::remove(std::filesystem::u8path(filename),error);
        auto it=open_tiles.find(directory);
        if (it!=open_tiles.end()) {
            it->second.erase(this);
            if (it->second.empty()) open_tiles.erase(it);
        }
    }
    ~Tiles() { close(); }
    int size(int k) const { return std::min(rows, n-k*rows); }
    void release_stream() {
        if (transient && file) {
            int rc=std::fclose(file);
            file=nullptr;
            if (rc) throw std::runtime_error("Cannot flush scratch tile");
        }
    }
    void seek(int k,int j=0) {
        if (!file) {
            if (closed || mapped) throw std::runtime_error("Invalid tile access");
#ifdef _WIN32
            file=_wfopen(std::filesystem::u8path(filename).c_str(), L"r+b");
#else
            file=std::fopen(filename.c_str(), "r+b");
#endif
            if (!file) throw std::runtime_error("Cannot reopen tile store");
        }
        long long offset = 8LL*((long long)k*rows*m + (long long)j*size(k));
#ifdef _WIN32
        if (_fseeki64(file,offset,SEEK_SET)) throw std::runtime_error("Tile seek failed");
#else
        if (fseeko(file,offset,SEEK_SET)) throw std::runtime_error("Tile seek failed");
#endif
    }
    void flush() {
        if (dirty) { seek(cached); if(std::fwrite(cache.data(),sizeof(double),cache.size(),file)!=cache.size()) throw std::runtime_error("Tile write failed"); dirty=false; }
    }
    void load(int k) {
        if(k==cached) return;
        flush(); seek(k); cache.resize((size_t)size(k)*m);
        if(std::fread(cache.data(),sizeof(double),cache.size(),file)!=cache.size()) throw std::runtime_error("Incomplete tile store");
        cached=k;
        release_stream();
    }
    double get(int i,int j) { if(mapped)return mapped[i+(size_t)n*j]; load(i/rows); return cache[i%rows+(size_t)size(cached)*j]; }
    void put(int i,int j,double v) {
        if (read_only) throw std::runtime_error("Cannot update the observation file");
        if(mapped){mapped[i+(size_t)n*j]=v;return;} load(i/rows); cache[i%rows+(size_t)size(cached)*j]=v; dirty=true; }
    void stripe(int j,int w,double *a,bool write) {
        if (read_only && write) throw std::runtime_error("Cannot update the observation file");
        if (mapped) {
            // Bulk reads under memory pressure use a temporary view. Drop
            // these pages from the working set after copying the stripe,
            // keeping the permanent view cold for occasional local reads.
#ifdef _WIN32
            if (streamed) {
                auto p = static_cast<const double*>(MapViewOfFile(streamed, FILE_MAP_READ, 0, 0, 0));
                if (p) {
                    std::copy_n(p + (size_t)n*j, (size_t)n*w, a);
                    UnmapViewOfFile(p);
                    return;
                }
            }
#endif
            double *ptr = mapped+(size_t)n*j;
            if(write)std::copy_n(a,(size_t)n*w,ptr);
            else std::copy_n(ptr,(size_t)n*w,a);
            return;
        }
        flush(); cached=-1;
        Vec b((size_t)std::min(rows,n)*w);
        for(int k=0;k*rows<n;++k) {
            const int nr=size(k); const size_t count=(size_t)nr*w;seek(k,j);
            if(write) {
                for(int c=0;c<w;++c) std::copy_n(a+k*rows+(size_t)n*c,nr,b.data()+(size_t)nr*c);
                if(std::fwrite(b.data(),8,count,file)!=count) throw std::runtime_error("Short stripe write");
            } else {
                if(std::fread(b.data(),8,count,file)!=count) throw std::runtime_error("Short stripe read");
                for(int c=0;c<w;++c) std::copy_n(b.data()+(size_t)nr*c,nr,a+k*rows+(size_t)n*c);
            }
        }
        release_stream();
    }
};
// [[Rcpp::export]]
void disk_close_scratch(std::string directory) {
    auto it=open_tiles.find(directory);
    while(it!=open_tiles.end()) {
        (*it->second.begin())->close();
        it=open_tiles.find(directory);
    }
}
struct Span {
    int lo=0;
    Vec v;
    int end() const { return lo+(int)v.size(); }
    double get(int i) const { return i>=lo && i<end() ? v[i-lo] : 0.; }
    void replace(int start,const Vec &a) {
        size_t i=0,k=a.size();
        while(i<k && a[i]==0.) ++i;
        while(k>i && a[k-1]==0.) --k;
        lo=k>i ? start+(int)i : 0; v.assign(a.begin()+i,a.begin()+k);
    }
};
struct Profiles { int n; std::vector<Span> cols; Profiles(int n_,int k):n(n_),cols(k){} };
// Read a single row in the global purity order. The ordinary tile
// layout stores candidate spectra one row per tile.
void read_pool_candidate(SEXP ptr, int row, int width, double *out) {
    if (TYPEOF(ptr)!=EXTPTRSXP) stop("Missing candidate matrix");
    XPtr<Tiles> a(ptr);
    if (!a.get() || a->closed || row<0 || row>=a->n || a->m!=width)
        stop("Invalid candidate spectrum");
    for (int j=0;j<width;++j) out[j]=a->get(row,j);
}

// Reuse the immutable little-endian observation file on Windows. The
// solver owns the view only. Its checkpoint survives scratch cleanup.
// [[Rcpp::export]]
SEXP disk_observed(std::string path, int n, int m, std::string directory, bool stream=false) {
#ifdef _WIN32
    SEXP option = Rf_GetOption1(Rf_install("logconNMF.map"));
    if (sizeof(void*)<8 || (!Rf_isNull(option) && Rf_asLogical(option)!=TRUE)) return R_NilValue;
    std::error_code ec;
    auto bytes=std::filesystem::file_size(std::filesystem::u8path(path),ec);
    if (ec || n<1 || m<1 || bytes!=static_cast<uintmax_t>(n)*m*sizeof(double))
        stop("Incompatible observation checkpoint.");
    XPtr<Tiles> t(new Tiles(path,n,m,n,false,directory,stream),true);
    if (t->streamed) t.attr("streamed")=true;
    if (t->mapped) { t.attr("mapped")=true; return t; }
    t->close();
#endif
    return R_NilValue;
}
// [[Rcpp::export]]
SEXP disk_make(std::string path, NumericMatrix a, int tile=96) {
    XPtr<Tiles> t(new Tiles(path,a.nrow(),a.ncol(),tile,true),true);
    t->stripe(0,t->m,REAL(a),true);
    if (t->mapped) t.attr("mapped")=true;
    return t;
}
// [[Rcpp::export]]
NumericMatrix disk_slice(SEXP ptr,IntegerVector r,IntegerVector c) {
    XPtr<Tiles> t(ptr); NumericMatrix out(no_init(r.size(),c.size()));
    for (int i:r) if(i<1 || i>t->n) stop("Row outside scratch matrix");
    for (int j:c) if(j<1 || j>t->m) stop("Column outside scratch matrix");
    if (t->mapped) {
        if (!r.size() || !c.size()) return out;
        const int *rr=INTEGER(r), *cc=INTEGER(c);
        const size_t nr=r.size();
        bool span=true;
        for(size_t i=1;i<nr;++i)if(rr[i]!=rr[i-1]+1){span=false;break;}
        double* dest=REAL(out);
        for(int j=0;j<c.size();++j,dest+=nr){
            const double *col=t->mapped+(size_t)(cc[j]-1)*t->n;
            if(span)std::copy_n(col+rr[0]-1,nr,dest);
            else for(size_t i=0;i<nr;++i)dest[i]=col[rr[i]-1];
        }
        return out;
    }
    for(int i=0;i<r.size();++i) { int row=r[i]-1; t->load(row/t->rows);
        for(int j=0;j<c.size();++j) out(i,j)=t->cache[row%t->rows+(size_t)t->size(t->cached)*(c[j]-1)];
    } return out;
}
// [[Rcpp::export]]
void disk_write(SEXP ptr,IntegerVector r,IntegerVector c,NumericMatrix a) {
    XPtr<Tiles> t(ptr);
    if(r.size()!=a.nrow() || c.size()!=a.ncol()) stop("Wrong update dimensions");
    for (int i:r) if(i<1 || i>t->n) stop("Row outside scratch matrix");
    for (int j:c) if(j<1 || j>t->m) stop("Column outside scratch matrix");
    for(int i=0;i<r.size();++i) for(int j=0;j<c.size();++j) t->put(r[i]-1,c[j]-1,a(i,j));
}
// [[Rcpp::export]]
NumericMatrix disk_stripe(SEXP ptr,int first,int width) {
    XPtr<Tiles> t(ptr); if(first<1||width<1||first+width-1>t->m) stop("Invalid stripe");
    NumericMatrix out(t->n,width); t->stripe(first-1,width,REAL(out),false); return out;
}
// Transfer disjoint sample files concurrently, within the same stripe budget.
// Resolve R objects on the calling thread. Workers only handle native buffers.
// [[Rcpp::export]]
void disk_sweep_io(List samples, List buffers, int first, int width, bool profile,
                   bool store, int threads) {
    if (samples.size() != buffers.size() || first < 1 || width < 1)
        stop("Invalid sweep stripe");
    struct Transfer { Tiles *file; double *ptr; };
    std::vector<Transfer> jobs;
    std::set<Tiles*> files;
    std::set<double*> blocks;
    for (R_xlen_t i = 0; i < samples.size(); ++i) {
        Environment x((SEXP)samples[i]), b((SEXP)buffers[i]);
        for (const char *key : {"y", "mu", "bg"}) {
            if ((store && key[0] == 'y') || (profile && key[0] == 'b')) continue;
            List src = x[key];
            Tiles *file = XPtr<Tiles>((SEXP)src["ptr"]).get();
            if (first > file->m || width > file->m - first + 1)
                stop("Invalid sweep dimensions");
            if (!store && (!b.exists(key) || Rf_nrows(b[key]) != file->n || Rf_ncols(b[key]) != width))
                b[key] = NumericMatrix(no_init(file->n, width));
            SEXP target = b[key];
            if (TYPEOF(target) != REALSXP || !Rf_isMatrix(target) ||
                Rf_nrows(target) != file->n || Rf_ncols(target) != width)
                stop("Invalid sweep buffer");
            double *ptr = REAL(target);
            if (!files.insert(file).second || !blocks.insert(ptr).second) threads = 1;
            jobs.push_back({file, ptr});
        }
    }
    parallel_blocks(jobs.size(), threads, [&](int j) {
        jobs[j].file->stripe(first - 1, width, jobs[j].ptr, store);
    });
}
// [[Rcpp::export]]
void disk_store_stripe(SEXP ptr,int first,NumericMatrix a) {
    XPtr<Tiles> t(ptr); if(first<1||a.nrow()!=t->n||first+a.ncol()-1>t->m) stop("Invalid stripe");
    t->stripe(first-1,a.ncol(),REAL(a),true);
}
// Scan rows are sorted and unique. Read each affected tile stripe once.
void selected_stripe(Tiles &t,IntegerVector r,int first,NumericMatrix a,bool write){
    const int m=a.ncol(),n=r.size();
    if (write && t.read_only) stop("Cannot update the observation file");
    if(a.nrow()!=n||first<1||first-1+m>t.m)stop("Invalid selected stripe");
    for (int i=0;i<n;++i)
        if(r[i]<1 || r[i]>t.n || (i>0 && r[i]<=r[i-1]))stop("Invalid selected rows");
    if(t.mapped) {
        for(int j=0;j<m;++j)for(int i=0;i<n;++i){
            double &v=t.mapped[r[i]-1+(size_t)t.n*(first-1+j)];
            if(write)v=a(i,j);else a(i,j)=v;
        }
        return;
    }
    t.flush();t.cached=-1;
    Vec tile;
    for(int at=0;at<n;){
        int k=(r[at]-1)/t.rows,nr=t.size(k),end=at;
        while(end<n && (r[end]-1)/t.rows==k)++end;
        tile.resize((size_t)nr*m);
        t.seek(k,first-1);
        if(!write || end-at!=nr){
            if(std::fread(tile.data(),8,tile.size(),t.file)!=tile.size())stop("Short selected-stripe read");
        }
        for(int j=0;j<m;++j)for(int s=at;s<end;++s){
            double &v=tile[(r[s]-1)%t.rows+(size_t)j*nr];
            if(write)v=a(s,j);else a(s,j)=v;
        }
        if(write){
            t.seek(k,first-1);
            if(std::fwrite(tile.data(),8,tile.size(),t.file)!=tile.size())stop("Short selected-stripe write");
        }
        at=end;
    }
    t.release_stream();
}
// [[Rcpp::export]]
NumericMatrix disk_selected_stripe(SEXP ptr,IntegerVector rows,int first,int width){
    XPtr<Tiles> t(ptr);NumericMatrix out(rows.size(),width);
    selected_stripe(*t,rows,first,out,false);return out;
}
// [[Rcpp::export]]
void disk_store_selected(SEXP ptr,IntegerVector rows,int first,NumericMatrix a){
    XPtr<Tiles> t(ptr);selected_stripe(*t,rows,first,a,true);
}
// [[Rcpp::export]]
SEXP span_new(int n,int k) { return XPtr<Profiles>(new Profiles(n,k),true); }
// [[Rcpp::export]]
SEXP span_select(SEXP ptr,IntegerVector ids) {
    XPtr<Profiles> h(ptr), out(new Profiles(h->n,ids.size()),true);
    for(int j=0;j<ids.size();++j) if(ids[j]>0) out->cols[j]=h->cols.at(ids[j]-1);
    return out;
}
// The split step appends to its own mutable state. Regional fits and saved
// checkpoints have independent profile storage.
// [[Rcpp::export]]
void span_append_column(SEXP ptr) {
    XPtr<Profiles> h(ptr);
    h->cols.emplace_back();
}
// Commit a regional solution by copying each compact span exactly once.
// [[Rcpp::export]]
void span_assign_columns(SEXP dst, IntegerVector ids, SEXP src) {
    XPtr<Profiles> out(dst), in(src);
    if(out->n!=in->n || ids.size()!=(int)in->cols.size())stop("Profile assignment dimensions");
    if(out.get()==in.get()){
        const auto original=in->cols;
        for(int j=0;j<ids.size();++j)out->cols.at(ids[j]-1)=original[j];
    }else{
        for(int j=0;j<ids.size();++j)out->cols.at(ids[j]-1)=in->cols[j];
    }
}
// [[Rcpp::export]]
IntegerVector span_participating(List data, IntegerVector ids) {
    std::vector<int> result;
    for(int si=0;si<data.size();++si){
        Environment x((SEXP)data[si]);
        List shape=x["h"];
        XPtr<Profiles> h((SEXP)shape["ptr"]);
        for(int k:ids)if(!h->cols.at(k-1).v.empty()){result.push_back(si+1);break;}
    }
    return wrap(result);
}
// Preserve the reference reduction order. Padding an occupied profile
// with zero scans makes no change to either of these long-double sums.
// [[Rcpp::export]]
NumericVector span_total_mass(List data, IntegerVector ids, int threads) {
    if (threads < 1) stop("Invalid thread count");
    std::vector<const Profiles*> states;
    for (SEXP item : data) {
        Environment sample(item);
        List h = sample["h"];
        states.push_back(XPtr<Profiles>((SEXP)h["ptr"]).get());
    }
    std::vector<int> selected(ids.begin(),ids.end());
    for (int &k : selected) {
        --k;
        if (k < 0 || (!states.empty() && (size_t)k >= states[0]->cols.size()))
            stop("Invalid profile column");
    }
    NumericVector answer(selected.size());
    double *out = REAL(answer);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if(threads>1 && selected.size()>1)
#endif
    for (int j=0;j<(int)selected.size();++j) {
        long double total=0;
        for (const auto *h : states) {
            const auto &values=h->cols[selected[j]].v;
            total+=(double)std::accumulate(values.begin(),values.end(),(long double)0);
        }
        out[j]=(double)total;
    }
    return answer;
}
// Normalize once after visiting every ion. Accumulate left-to-right in
// double precision, as the package does when all channels are in one block.
// [[Rcpp::export]]
void span_normalize(List data,NumericMatrix spectra,IntegerVector ids){
    std::vector<Profiles*> shapes;
    for(SEXP item:data){
        Environment sample(item);List h=sample["h"];
        shapes.push_back(XPtr<Profiles>((SEXP)h["ptr"]).get());
    }
    for(int id:ids){
        const int k=id-1;
        if(k<0 || k>=spectra.nrow())stop("Invalid spectrum to normalize");
        bool live=false;
        for(const auto *h:shapes)if(!h->cols[k].v.empty()){live=true;break;}
        if(!live)continue;
        double scale=0;
        for(int j=0;j<spectra.ncol();++j)scale+=spectra(k,j);
        for(auto *h:shapes){
            auto &span=h->cols[k];
            if(scale==0){span.v.clear();span.lo=0;}
            else for(double &value:span.v)value*=scale;
        }
        if(scale>0)for(int j=0;j<spectra.ncol();++j)spectra(k,j)/=scale;
    }
}
// Restrict a spectral update to the union of occupied scan intervals. The
// order of samples, scans and selected coefficients matches the full kernel.
// [[Rcpp::export]]
List span_selected_rows(SEXP ptr,IntegerVector ids){
    XPtr<Profiles> h(ptr);
    std::vector<int> count(h->n+1),rows;
    for(int k:ids){
        const auto &v=h->cols.at(k-1);
        if(!v.v.empty()){++count[v.lo];--count[v.end()];}
    }
    std::vector<int> index(h->n);
    int active=0;
    for(int i=0;i<h->n;++i){active+=count[i];if(active){index[i]=rows.size();rows.push_back(i+1);}}
    XPtr<Profiles> out(new Profiles(rows.size(),ids.size()),true);
    for(int j=0;j<ids.size();++j){
        const auto &v=h->cols[ids[j]-1];
        if(!v.v.empty()){out->cols[j]=v;out->cols[j].lo=index[v.lo];}
    }
    return List::create(_["rows"]=wrap(rows),_["ptr"]=out);
}
// [[Rcpp::export]]
void span_write(SEXP ptr,IntegerVector rows,IntegerVector ids,NumericMatrix a) {
    XPtr<Profiles> h(ptr); if(a.nrow()!=rows.size()||a.ncol()!=ids.size()) stop("Profile dimensions");
    if(!rows.size()) return;
    auto limits=std::minmax_element(rows.begin(),rows.end());
    if(*limits.first<1 || *limits.second>h->n)stop("Profile scan outside range");
    for(int j=0;j<ids.size();++j) {
        auto &s=h->cols.at(ids[j]-1); int lo=*limits.first-1, hi=*limits.second;
        if(!s.v.empty()){lo=std::min(lo,s.lo);hi=std::max(hi,s.end());}
        Vec v(hi-lo);
        if(!s.v.empty()) std::copy(s.v.begin(),s.v.end(),v.begin()+s.lo-lo);
        for(int i=0;i<rows.size();++i) v.at(rows[i]-1-lo)=a(i,j);
        s.replace(lo,v);
    }
}
// [[Rcpp::export]]
NumericMatrix span_slice(SEXP ptr,IntegerVector rows,IntegerVector ids) {
    XPtr<Profiles> h(ptr); NumericMatrix a(rows.size(),ids.size());
    for(int j=0;j<ids.size();++j) {auto &s=h->cols.at(ids[j]-1);
        for(int i=0;i<rows.size();++i) a(i,j)=s.get(rows[i]-1);}
    return a;
}
// [[Rcpp::export]]
List span_csc(SEXP ptr) {
    XPtr<Profiles> h(ptr); std::vector<int> i; Vec x; IntegerVector p(h->cols.size()+1);
    for(size_t j=0;j<h->cols.size();++j){auto &s=h->cols[j];
        for(int t=s.lo;t<s.end();++t) if(s.get(t)>0){i.push_back(t);x.push_back(s.get(t));}
        p[j+1]=i.size();}
    return List::create(_["i"]=i,_["x"]=x,_["p"]=p);
}
// [[Rcpp::export]]
void span_from_csc(SEXP ptr,IntegerVector i,IntegerVector p,NumericVector x){
    XPtr<Profiles> h(ptr);
    for(int j=0;j<p.size()-1;++j){
        int first=p[j],last=p[j+1];
        while(first<last && x[first]==0)++first;
        while(last>first && x[last-1]==0)--last;
        if(first==last)continue;
        auto &s=h->cols[j];s.lo=i[first];s.v.assign(i[last-1]-s.lo+1,0);
        for(int l=first;l<last;++l)s.v[i[l]-s.lo]=x[l];
    }
}
// [[Rcpp::export]]
NumericVector span_stats(SEXP ptr,NumericVector time,int kind,bool check=false) {
    XPtr<Profiles> h(ptr);NumericVector out(h->cols.size());
    for(size_t k=0;k<h->cols.size();++k){auto &s=h->cols[k];if(s.v.empty())continue;
        if(kind==0)out[k]=std::accumulate(s.v.begin(),s.v.end(),(long double)0);
        else {double error=0; Vec t(time.begin()+s.lo,time.begin()+s.end());
            out[k]=logcon_counts::face(t,s.v,&error); if(check&&error>1e-6)stop("Nonconcave profile");}}
    return out;
}
// [[Rcpp::export]]
void span_rescale(SEXP ptr,NumericVector scales,IntegerVector ids){
    XPtr<Profiles> h(ptr);for(int j:ids){auto &s=h->cols[j-1];
      if(scales[j-1]==0){s.v.clear();s.lo=0;continue;}for(double &v:s.v)v*=scales[j-1];}
}
// [[Rcpp::export]]
NumericMatrix span_ranges(SEXP ptr,double fraction=0) {
    XPtr<Profiles> h(ptr);NumericMatrix b(h->cols.size(),2);
    for(size_t j=0;j<h->cols.size();++j){auto &s=h->cols[j];if(s.v.empty()){b(j,0)=R_PosInf;b(j,1)=R_NegInf;continue;}
      double cutoff=fraction*logcon_counts::maximum(s.v);int i=0,k=s.v.size()-1;
      while (s.v[i] < cutoff) ++i;
      while (s.v[k] < cutoff) --k;
      b(j,0)=s.lo+i+1;b(j,1)=s.lo+k+1;}return b;
}

struct View {
    double *ptr; int rows,cols;
    View(Tiles *a):ptr(a->mapped),rows(a->n),cols(a->m){
        if(!ptr) stop("Unmapped scratch view");
    }
    View(NumericMatrix a):ptr(REAL(a)),rows(a.nrow()),cols(a.ncol()){}
    double &operator()(int i,int j) const{return ptr[i+(size_t)rows*j];}
};
std::vector<int> indexes(IntegerVector ids){std::vector<int> a(ids.begin(),ids.end());for(int &i:a)--i;return a;}
// With the proposed common spectrum fixed, candidate elution profiles are
// independent across injections. Only the subsequent spectrum fit couples them.
// [[Rcpp::export]]
List cc_fusion_profiles(List blocks, List starts, NumericVector spectrum,
                        double price, int threads) {
    if (blocks.size() != starts.size()) stop("Incompatible fusion starts.");
    if (!blocks.size()) return List::create();
    const Vec p(spectrum.begin(), spectrum.end());
    struct Input { View y, off; Vec time, h; double phi; };
    std::vector<Input> jobs;
    for (R_xlen_t i = 0; i < blocks.size(); ++i) {
        List b = blocks[i];
        Input x{View(as<NumericMatrix>(b["y"])), View(as<NumericMatrix>(b["off"])),
                as<Vec>(b["t"]), as<Vec>(starts[i]), as<double>(b["phi"])};
        if (x.y.rows != x.off.rows || x.y.cols != x.off.cols ||
            x.y.rows != (int)x.h.size() || x.h.size() != x.time.size() || x.y.cols != (int)p.size())
            stop("Incompatible fusion window.");
        jobs.push_back(std::move(x));
    }
    parallel_blocks(jobs.size(), std::min<int>(threads, jobs.size()), [&](int i) {
        auto &x = jobs[i];
        Window w(x.y.rows, x.y.cols);
        for (int r = 0; r < w.n; ++r)
            for (int j = 0; j < w.m; ++j) {
                size_t k = (size_t)r * w.m + j;
                w.y[k] = x.y(r, j);
                w.o[k] = x.off(r, j);
            }
        double gain;
        x.h = w.update(x.time, p, x.h, x.phi, price, gain);
    });
    List result(jobs.size());
    for (size_t i = 0; i < jobs.size(); ++i) {
        NumericMatrix h(jobs[i].y.rows, 1);
        std::copy(jobs[i].h.begin(), jobs[i].h.end(), h.begin());
        result[i] = h;
    }
    return result;
}

static View array_view(SEXP x) {
    if (TYPEOF(x)==EXTPTRSXP) return View(XPtr<Tiles>(x).get());
    return View(as<NumericMatrix>(x));
}
struct CompactSample {
  View y,bg,mean; SEXP z; View alpha; Profiles *h; Vec t,warp; double phi,width;
  CompactSample(Environment x):y(array_view(x["y"])),bg(array_view(x["bg"])),mean(array_view(x["mu"])),
      z(x["z"]),alpha(as<NumericMatrix>(x["alpha"])),h(XPtr<Profiles>((SEXP)x["ptr"]).get()),
      t(as<Vec>(x["t"])),warp(as<Vec>(x["warp"])),phi(as<double>(x["phi"])),width(as<double>(x["width"])){}
};
std::vector<CompactSample> samples(List a){std::vector<CompactSample> s;for(SEXP v:a)s.emplace_back(Environment(v));return s;}

struct ProfileFileSample {
    Tiles *y,*mean;Profiles *h;Vec t,warp;double phi,width;
    ProfileFileSample(Environment x):t(as<Vec>(x["t"])),warp(as<Vec>(x["warp"])),
        phi(as<double>(x["phi"])),width(as<double>(x["width"])){
        List yy=x["y"],mm=x["mu"],hh=x["h"];
        y=XPtr<Tiles>((SEXP)yy["ptr"]).get();mean=XPtr<Tiles>((SEXP)mm["ptr"]).get();
        h=XPtr<Profiles>((SEXP)hh["ptr"]).get();
    }
};
// Use local tile access when a sweep's predicted scan windows touch fewer
// tiles than sequentially reading one copy of the entire injection.
// [[Rcpp::export]]
LogicalVector profile_tile_plan(List data,IntegerVector order,NumericMatrix bands,bool birth){
    LogicalVector direct(data.size());
    for(int si=0;si<data.size();++si){
        ProfileFileSample x((SEXP)data[si]);
        if (x.y->mapped && x.mean->mapped) {direct[si]=true;continue;}
        int n=x.h->n,tiles=0,full=(n+x.y->rows-1)/x.y->rows;
        for(int k:order){const auto &v=x.h->cols[k-1];if(!birth && v.v.empty())continue;
            int lo=std::lower_bound(x.warp.begin(),x.warp.end(),bands(k-1,0)-x.width)-x.warp.begin();
            int hi=std::lower_bound(x.warp.begin(),x.warp.end(),bands(k-1,1)+x.width)-x.warp.begin();
            if(!v.v.empty()){lo=std::min(lo,v.lo);hi=std::max(hi,v.end());}
            if(lo<hi)tiles+=(hi-1)/x.y->rows-lo/x.y->rows+1;
            if(tiles>=full)break;
        }
        direct[si]=tiles<full;
    }
    return direct;
}

static double read_cell(const View &a,int i,int j) { return a(i,j); }
static double read_cell(Tiles *a,int i,int j) { return a->get(i,j); }
static void write_cell(const View &a,int i,int j,double v) { a(i,j)=v; }
static void write_cell(Tiles *a,int i,int j,double v) { a->put(i,j,v); }

template<class Sample>
static double update_profiles(std::vector<Sample> &s, NumericMatrix spectra, IntegerVector order,
                              NumericMatrix bands, double price, bool birth, int threads, bool missing_only=false) {
    View p(spectra), b(bands);
    auto ord = indexes(order);
    std::vector<std::vector<int>> active_ions(p.rows);
    std::vector<Vec> active_pcs(p.rows);
    for (int k : ord) {
        if (!active_ions[k].empty()) continue;
        for (int j = 0; j < p.cols; ++j)
            if (p(k, j) > 0) {
                active_ions[k].push_back(j);
                active_pcs[k].push_back(p(k, j));
            }
    }
    Vec change(s.size());
    const int ns = s.size();
    parallel_blocks(ns, threads, [&](int si) {
        auto &x = s[si];
        const int n = x.h->n;
        for (int k : ord) {
            const auto &ion = active_ions[k];
            const auto &pc = active_pcs[k];
            if (ion.empty())
                continue;
            Span &span=x.h->cols[k];
            int lo=span.v.empty()?n:span.lo, hi=span.end();
            if ((hi == 0 && !birth) || (missing_only && hi != 0))
                continue;
            lo = std::min(lo,
                          (int)(std::lower_bound(x.warp.begin(), x.warp.end(), b(k, 0) - x.width) -
                                x.warp.begin()));
            hi = std::max(hi,
                          (int)(std::lower_bound(x.warp.begin(), x.warp.end(), b(k, 1) + x.width) -
                                x.warp.begin()));
            if (lo >= hi)
                continue;
            for (;;) {
                Window w(hi - lo, ion.size());
                Vec prev(w.n), t = logcon_counts::slice(x.t, lo, hi);
                for (int i = 0; i < w.n; ++i) {
                    prev[i] = span.get(lo+i);
                    for (int j = 0; j < w.m; ++j) {
                        const size_t ij = (size_t)i * w.m + j;
                        w.y[ij] = read_cell(x.y, lo+i, ion[j]);
                        w.o[ij] = std::max(1e-8, read_cell(x.mean, lo+i, ion[j]) - prev[i] * pc[j]);
                    }
                }
                double gain;
                Vec v = w.update(t, pc, prev, x.phi, price, gain);
                double cutoff = .01 * logcon_counts::maximum(v);
                int extend = std::max(3, (hi - lo) / 2);
                int l = v.front() > cutoff ? std::max(0, lo - extend) : lo,
                    r = v.back() > cutoff ? std::min(n, hi + extend) : hi;
                if (l != lo || r != hi) {
                    lo = l;
                    hi = r;
                    continue;
                }
                change[si] +=
                    gain + price * (logcon_counts::face(t, v) - logcon_counts::face(t, prev));
                for (int i = 0; i < w.n; ++i) {

                    for (int j = 0; j < w.m; ++j)
                        write_cell(x.mean, lo+i, ion[j], w.o[(size_t)i*w.m+j] + v[i]*pc[j]);
                }
                span.replace(lo,v);
                break;
            }
        }
    });
    return logcon_counts::sum(change);
}

// [[Rcpp::export]]
double span_profile_sweep(List data, NumericMatrix spectra, IntegerVector order,
                          NumericMatrix bands, double price, bool birth, int threads, bool missing_only=false) {
    auto batch=samples(data);
    return update_profiles(batch,spectra,order,bands,price,birth,threads,missing_only);
}

// [[Rcpp::export]]
double tile_profile_sweep(List data, NumericMatrix spectra, IntegerVector order,
                          NumericMatrix bands, double price, bool birth, int threads, bool missing_only=false) {
    std::vector<ProfileFileSample> batch;
    for (SEXP a : data) batch.emplace_back(Environment(a));
    return update_profiles(batch,spectra,order,bands,price,birth,threads,missing_only);
}


// The baseline is usually a local spline basis. Retain its nonzero
// coefficients in scan order, together with the scaled IRLS predictor.
struct BackgroundTerm {
    std::vector<int> rows;
    Vec value, profile;
    double total = 0;
    void append(int i, double v, double phi) {
        rows.push_back(i);
        value.push_back(v);
        profile.push_back(v / phi);
    }
};

static std::vector<BackgroundTerm> background_terms(const CompactSample &x) {
    std::vector<BackgroundTerm> result(x.alpha.rows);
    if (Rf_inherits(x.z, "dgCMatrix")) {
        S4 z(x.z);
        IntegerVector dim = z.slot("Dim"), row = z.slot("i"), ptr = z.slot("p");
        NumericVector value = z.slot("x");
        if (dim[0] != x.y.rows || dim[1] != x.alpha.rows)
            stop("Incompatible sparse background basis");
        for (int k = 0; k < dim[1]; ++k) {
            auto &b = result[k];
            const int size = ptr[k+1]-ptr[k];
            b.rows.reserve(size);
            b.value.reserve(size);
            b.profile.reserve(size);
            for (int j = ptr[k]; j < ptr[k+1]; ++j)
                if (value[j] > 0) b.append(row[j], value[j], x.phi);
        }
    } else {
        NumericMatrix z(x.z);
        if (z.nrow() != x.y.rows || z.ncol() != x.alpha.rows)
            stop("Incompatible dense background basis");
        for (int k = 0; k < z.ncol(); ++k)
            for (int i = 0; i < z.nrow(); ++i)
                if (z(i, k) > 0) result[k].append(i, z(i, k), x.phi);
    }
    for (auto &b : result) b.total = logcon_counts::sum(b.profile);
    return result;
}

// [[Rcpp::export]]
double span_spectral_stripe(List data, NumericMatrix spectra, IntegerVector order, double price,
                         bool track, int threads, bool background = true) {
    auto s = samples(data);
    View p(spectra);
    auto ord = indexes(order);
    struct Entry {
        int si, i;
        double raw;
    };
    std::vector<std::vector<Entry>> positions(p.rows);
    std::vector<Vec> profiles(p.rows);
    Vec totals(p.rows);
    for (int k : ord) {
        for (int si = 0; si < (int)s.size(); ++si)
            for (int i=s[si].h->cols[k].lo;i<s[si].h->cols[k].end();++i) {
                double h = s[si].h->cols[k].get(i);
                if (h > 0) {
                    positions[k].push_back({si, i, h});
                    profiles[k].push_back(h / s[si].phi);
                }
            }
        totals[k] = logcon_counts::sum(profiles[k]);
    }
    std::vector<std::vector<BackgroundTerm>> bases;
    if (background) {
        bases.reserve(s.size());
        for (const auto &x : s) bases.emplace_back(background_terms(x));
    }
    Vec inv_phi(s.size());
    for (size_t si = 0; si < s.size(); ++si)
        inv_phi[si] = 1.0 / s[si].phi;
    Vec gains(p.cols);
    parallel_blocks(p.cols,threads,[&](int j) {
        Vec y, o, raw;
        for (int k : ord) {
            auto &at = positions[k];
            int n = at.size();
            if (!n)
                continue;
            y.resize(n);
            o.resize(n);
            raw.resize(n);
            double old = p(k, j);
            for (int i = 0; i < n; ++i) {
                auto &e = at[i];
                auto &x = s[e.si];
                const double ip = inv_phi[e.si];
                y[i] = x.y(e.i, j) * ip;
                raw[i] = std::max(1e-8, x.mean(e.i, j) - e.raw * old);
                o[i] = raw[i] * ip;
            }
            auto fit = logcon_counts::solve_ion(y.data(), o.data(), profiles[k].data(), n,
                                                totals[k], old, price, track);
            p(k, j) = fit.value;
            gains[j] += fit.gain;
            if (old == 0 && fit.value == 0)
                continue;
            for (int i = 0; i < n; ++i) {
                auto &e = at[i];
                s[e.si].mean(e.i, j) = raw[i] + e.raw * fit.value;
            }
        }
        // Background coefficients are unpenalised, sample-specific nonnegative fits.
        // A restricted sweep holds them fixed. Each updated component already
        // writes a nonnegative mean on its occupied scans.
        if (!background)
            return;
        for (size_t si = 0; si < s.size(); ++si) {
            auto &x = s[si];
            for (int k = 0; k < x.alpha.rows; ++k) {
                const auto &b = bases[si][k];
                y.resize(b.rows.size());
                o.resize(b.rows.size());
                double old = x.alpha(k, j);
                for (size_t t = 0; t < b.rows.size(); ++t) {
                    int i = b.rows[t];
                    y[t] = x.y(i, j) / x.phi;
                    o[t] = std::max(1e-8, x.mean(i, j) - b.value[t] * old) / x.phi;
                }
                auto f = logcon_counts::solve_ion(y.data(), o.data(), b.profile.data(), b.rows.size(),
                                                  b.total, old, 0., track);
                for (size_t t = 0; t < b.rows.size(); ++t) {
                    int i = b.rows[t];
                    double dx = b.value[t] * (f.value - old);
                    x.mean(i, j) += dx;
                    x.bg(i, j) += dx;
                }
                x.alpha(k, j) = f.value;
                gains[j] += f.gain;
            }
        }
        for (auto &x : s)
            for (int i = 0; i < x.y.rows; ++i) {
                x.bg(i, j) = std::max(x.bg(i, j), 1e-8);
                x.mean(i, j) = std::max(x.mean(i, j), 1e-8);
            }
    });
    return 2 * logcon_counts::sum(gains);
}
#include "conditional_stream.h"

// Local rank moves use arbitrary rows or channels of the same model.
// [[Rcpp::export]]
NumericMatrix cc_model_slice(Environment x, IntegerVector rows, IntegerVector cols,
                             bool background) {
    stream_fit::Source view(x, background);
    NumericMatrix out(no_init(rows.size(), cols.size()));
    if (!rows.size() || !cols.size())
        return out;
    int lo = view.n, hi = 0;
    for (int i : rows) {
        if (i < 1 || i > view.n)
            stop("Invalid model row.");
        lo = std::min(lo, i - 1);
        hi = std::max(hi, i);
    }
    for (int j : cols)
        if (j < 1 || j > view.m)
            stop("Invalid model column.");
    bool direct = hi - lo == rows.size();
    for (int i = 0; direct && i < rows.size(); ++i)
        direct = rows[i] == lo + 1 + i;
    if (direct) {
        view.render(background ? REAL(out) : nullptr, background ? nullptr : REAL(out), lo, hi - lo,
                    0, cols.size(), INTEGER(cols));
    } else {
        Vec buffer(hi - lo);
        for (int j = 0; j < cols.size(); ++j) {
            view.render(background ? buffer.data() : nullptr, background ? nullptr : buffer.data(),
                        lo, hi - lo, cols[j] - 1, 1);
            for (int i = 0; i < rows.size(); ++i)
                out(i, j) = buffer[rows[i] - lo - 1];
        }
    }
    return out;
}

// Resolve R pointers on the calling thread, before entering OpenMP.
// [[Rcpp::export]]
void cc_stream_io(List samples, List buffers, int first, int width, bool profile, int threads) {
    struct Job {
        Tiles *observed;
        stream_fit::Source src;
        double *y, *bg, *mu;
    };
    if (samples.size() != buffers.size() || first < 1 || width < 1)
        stop("Invalid stream dimensions.");
    std::vector<Job> jobs;
    std::set<Tiles *> handles;
    std::set<double *> blocks;
    for (R_xlen_t i = 0; i < samples.size(); ++i) {
        Environment x((SEXP)samples[i]), b((SEXP)buffers[i]);
        List yy = x["y"];
        Tiles *file = XPtr<Tiles>((SEXP)yy["ptr"]).get();
        if (!handles.insert(file).second)
            threads = 1;
        if (first > file->m || width > file->m - first + 1)
            stop("Stripe outside observed matrix.");
        auto get = [&](const char *name) {
            if (!b.exists(name) || Rf_nrows(b[name]) != file->n || Rf_ncols(b[name]) != width)
                b[name] = NumericMatrix(no_init(file->n, width));
            SEXP v = b[name];
            if (TYPEOF(v) != REALSXP || !Rf_isMatrix(v))
                stop("Invalid reconstruction buffer.");
            if (!blocks.insert(REAL(v)).second)
                stop("Duplicated reconstruction buffer.");
            return REAL(v);
        };
        jobs.push_back(
            {file, stream_fit::Source(x), get("y"), profile ? nullptr : get("bg"), get("mu")});
    }
    parallel_blocks(jobs.size(), threads, [&](int i) {
        auto &q = jobs[i];
        q.observed->stripe(first - 1, width, q.y, false);
        q.src.render(q.bg, q.mu, 0, q.src.n, first - 1, width);
    });
}

struct DiskSample {
    Tiles *y,*mu,*bg; Profiles *h; Vec t; double phi;
    std::unique_ptr<stream_fit::Local> local;
    DiskSample(Environment x):y(pointer<Tiles>(x,"y")),mu(nullptr),bg(nullptr),
        h(pointer<Profiles>(x,"h")),t(as<Vec>(x["t"])),phi(as<double>(x["phi"])) {
        if (stream_fit::implicit(x)) local=std::make_unique<stream_fit::Local>(x);
        else {mu=pointer<Tiles>(x,"mu");bg=pointer<Tiles>(x,"bg");}
    }
    double mean(int i,int j) {return local?local->get(i,j):mu->get(i,j);}
    double floor_at(int i,int j) {return local?local->get(i,j,true):bg->get(i,j);}
    template<class T> static T *pointer(Environment x,const char *field){
        List a=x[field];return XPtr<T>((SEXP)a["ptr"]).get();
    }
};
// Preserve the reference kernel's column-major summation order within each
// injection. Independent injections use separate files and work buffers.
// [[Rcpp::export]]
NumericVector disk_deviances(List data, int threads) {
    struct Input {
        Tiles *y, *mu;
        double phi;
        std::unique_ptr<stream_fit::Source> model;
    };
    std::vector<Input> samples;
    for (SEXP sample : data) {
        Environment x(sample);
        Input a{DiskSample::pointer<Tiles>(x,"y"), nullptr, as<double>(x["phi"]),nullptr};
        if (stream_fit::implicit(x)) a.model=std::make_unique<stream_fit::Source>(x);
        else a.mu=DiskSample::pointer<Tiles>(x,"mu");
        if ((a.mu && (a.y->n != a.mu->n || a.y->m != a.mu->m)) || !(a.phi > 0))
            stop("Incompatible observed counts, means or dispersion.");
        samples.push_back(std::move(a));
    }
    NumericVector result(samples.size());
    double *values = REAL(result);
    std::vector<std::string> errors(samples.size());
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(threads)
#endif
    for (int si = 0; si < (int)samples.size(); ++si) {
        try {
            const auto &x = samples[si];
            const int n = x.y->n, m = x.y->m;
            if (x.mu && x.y->mapped && x.mu->mapped) {
                double total=0;
                for(size_t i=0; i<(size_t)n*m; ++i) {
                    const double v=x.y->mapped[i], mu=x.mu->mapped[i];
                    total += (v > 0 ? v * std::log(v / mu) : 0) - v + mu;
                }
                values[si]=2*total/x.phi;
                continue;
            }
            const int width = std::min(m, std::max(1, (1 << 20) / n));
            Vec observed((size_t)n * width), mean(observed.size());
            double total = 0;
            for (int j = 0; j < m; j += width) {
                const int w = std::min(width, m-j);
                x.y->stripe(j, w, observed.data(), false);
                if (x.model) x.model->render(nullptr,mean.data(),0,n,j,w);
                else x.mu->stripe(j, w, mean.data(), false);
                for (size_t i = 0; i < (size_t)n*w; ++i) {
                    const double v = observed[i], mu = mean[i];
                    total += (v > 0 ? v * std::log(v / mu) : 0) - v + mu;
                }
            }
            values[si] = 2 * total / x.phi;
        } catch (const std::exception &e) {
            errors[si] = e.what();
        }
    }
    for (const auto &error : errors)
        if (!error.empty()) stop("Cannot evaluate disk-backed deviance: %s",error.c_str());
    return result;
}
double loss_delta(double y,double old,double next) {
    double delta=next-old;
    if(y==0.0||delta==0.0)return delta;
    double r=delta/old;
    return delta-y*(std::abs(r)<.5 ? std::log1p(r) : std::log(next)-std::log(old));
}
// Calculate all deletion costs in temporal order on each sample, then
// follow the original global order. Only overlapping costs become stale.
// [[Rcpp::export]]
double disk_support(List data,NumericMatrix spectra,IntegerVector order,double price,int threads) {
    std::vector<DiskSample> s;for(SEXP a:data)s.emplace_back(Environment(a));
    View p(spectra); const int ns=s.size(), rank=p.rows;
    std::vector<std::vector<int>> ions(rank);
    for(int j=0;j<p.cols;++j)for(int k=0;k<rank;++k)if(p(k,j)>0)ions[k].push_back(j);
    Vec dev((size_t)ns*rank), merit(dev.size()); std::vector<char> stale(dev.size());
    auto cost=[&](int si,int k){
        auto &x=s[si];auto &v=x.h->cols[k];size_t at=(size_t)si*rank+k;
        if(v.v.empty())return;
        long double delta=0;
        const size_t n=v.v.size(),m=ions[k].size();
        Vec yy(n*m),mm(n*m);
        for(size_t i=0;i<n;++i)for(size_t j=0;j<m;++j){
            yy[i+n*j]=x.y->get(v.lo+i,ions[k][j]);mm[i+n*j]=x.mean(v.lo+i,ions[k][j]);}
        for(size_t j=0;j<m;++j)for(size_t i=0;i<n;++i)if(v.v[i]>0){
            double old=mm[i+n*j], o=std::max(1e-8,old-v.v[i]*p(k,ions[k][j]));
            delta+=loss_delta(yy[i+n*j],old,o);
        }
        dev[at]=2./x.phi*(double)delta;
        Vec tt(x.t.begin()+v.lo,x.t.begin()+v.end());
        merit[at]=dev[at]-price*logcon_counts::face(tt,v.v);
        stale[at]=false;
    };
    const std::vector<int> execution_order=indexes(order);
    std::vector<std::vector<std::vector<int>>> bins(ns);
    for(int si=0;si<ns;++si){auto &x=s[si];bins[si].resize(1+x.h->n/96);
      for(int k:order){auto &v=x.h->cols[k-1];if(!v.v.empty())for(int b=v.lo/96;b<=(v.end()-1)/96;++b)bins[si][b].push_back(k-1);}}
    parallel_blocks(ns,threads,[&](int si) {
        auto ord=execution_order;
        std::stable_sort(ord.begin(),ord.end(),[&](int a,int b){return s[si].h->cols[a].lo<s[si].h->cols[b].lo;});
        for(int k:ord)cost(si,k);
    });
    double gain=0;
    for(int k:indexes(order)){
        if(ions[k].empty())continue;
        long double benefit=0;
        for(int si=0;si<ns;++si){size_t at=(size_t)si*rank+k;if(stale[at])cost(si,k);benefit+=std::max(merit[at],0.);}
        bool retire=(double)benefit<=price*(ions[k].size()-1);
        for(int si=0;si<ns;++si){auto &x=s[si];auto &v=x.h->cols[k];size_t at=(size_t)si*rank+k;
            if(v.v.empty()||(!retire&&merit[at]>=0))continue;
            for(int b=v.lo/96;b<=(v.end()-1)/96;++b)for(int l:bins[si][b]){
                auto &w=x.h->cols[l];if(w.lo<v.end()&&v.lo<w.end())stale[(size_t)si*rank+l]=true;}
            if (x.local) x.local->invalidate();
            else for(int i=v.lo;i<v.end();++i)for(int j:ions[k])x.mu->put(i,j,std::max(1e-8,x.mean(i,j)-v.get(i)*p(k,j)));
            v.v.clear();v.lo=0;gain-=dev[at];merit[at]=dev[at]=0;
        }
        if(retire)for(int j:ions[k])p(k,j)=0;
    }return gain;
}
// [[Rcpp::export]]
IntegerVector span_bounds(SEXP ptr,IntegerVector ids) {
    XPtr<Profiles> h(ptr);int lo=h->n,hi=0;
    for(int j:ids){auto &v=h->cols.at(j-1);if(!v.v.empty()){lo=std::min(lo,v.lo);hi=std::max(hi,v.end());}}
    if (lo >= hi) return IntegerVector();
    return IntegerVector::create(lo+1,hi);
}
// [[Rcpp::export]]
NumericMatrix disk_screen(List data,NumericMatrix spectra,IntegerMatrix first,IntegerMatrix second,NumericMatrix weight,int threads) {
    std::vector<DiskSample>s;for(SEXP a:data)s.emplace_back(Environment(a));
    View p(spectra);const int rank=p.rows,ns=s.size();NumericMatrix out(rank,ns);
    if (first.nrow()!=rank || second.nrow()!=rank || weight.nrow()!=rank ||
        first.ncol()!=ns || second.ncol()!=ns || weight.ncol()!=ns) stop("Invalid proposal dimensions");
    for (R_xlen_t i=0;i<first.size();++i) {
        if(first[i]<0 || first[i]>rank || second[i]<0 || second[i]>rank || !std::isfinite(weight[i]) ||
           weight[i]<0 || weight[i]>1) stop("Invalid transfer proposal");
    }
    double *result=REAL(out),*weights=REAL(weight);int *one=INTEGER(first),*two=INTEGER(second);
    parallel_blocks(ns,threads,[&](int si) {auto &x=s[si];std::vector<int> ord(rank);std::iota(ord.begin(),ord.end(),0);
      std::stable_sort(ord.begin(),ord.end(),[&](int a,int b){return x.h->cols[a].lo<x.h->cols[b].lo;});
      for(int k:ord){auto &v=x.h->cols[k];size_t at=k+(size_t)si*rank;
        if(v.v.empty()){result[at]=NA_REAL;continue;}
        int f=one[at]-1,g=two[at]-1;double rem=0,onecost=0,mix=0;
        const size_t n=v.v.size();Vec yy(n*p.cols),mm(n*p.cols);
        for(size_t i=0;i<n;++i)for(int j=0;j<p.cols;++j){
          yy[i+n*j]=x.y->get(v.lo+i,j);mm[i+n*j]=x.mean(v.lo+i,j);}
        for(int j=0;j<p.cols;++j){double a=-p(k,j),b=f>=0?a+p(f,j):0,c=g>=0&&f>=0?a+(1-weights[at])*p(f,j)+weights[at]*p(g,j):0;
          if(a==0&&b==0&&c==0)continue;
          for(size_t i=0;i<n;++i){double m=mm[i+n*j],y=yy[i+n*j],val=v.v[i];
            if(a!=0)rem+=loss_delta(y,m,std::max(1e-8,m+a*val));
            if(b!=0)onecost+=loss_delta(y,m,std::max(1e-8,m+b*val));
            if(c!=0)mix+=loss_delta(y,m,std::max(1e-8,m+c*val));}}
        double best=f>=0?std::min(rem,onecost):rem;if(g>=0&&f>=0)best=std::min(best,mix);result[at]=2*best/x.phi;
      }});
    return out;
}


// A thread owns a sample's tile cache. Within a sample, visit profiles in
// order so an accepted interval changes the offset for the next update.
static std::vector<DiskSample> local_samples(List data, const View &p) {
    std::vector<DiskSample> samples;
    for (SEXP s : data) {
        samples.emplace_back(Environment(s));
        const auto &x = samples.back();
        if (x.h->cols.size() != size_t(p.rows) || x.t.size() != size_t(x.h->n) ||
            x.y->m != p.cols || x.y->n != x.h->n || !(x.phi > 0) ||
            (!x.local && (x.mu->m != p.cols || x.bg->m != p.cols ||
                          x.mu->n != x.h->n || x.bg->n != x.h->n)))
            stop("Incompatible count data, profiles and shared spectra.");
    }
    return samples;
}

// At fixed heights the gain is additive over scans. A prefix minimum
// identifies the maximum-gain nonempty subinterval in one pass. The
// update is conditional on the original ions, including the two tails.
static bool trim_interval(DiskSample &x, int k, const std::vector<int> &ions,
                          const Vec &p, double price) {
    Span &s = x.h->cols[k];
    const int n = s.v.size(), m = ions.size();
    if (n < 2 || m == 0) return false;
    Window full(n, m);
    Vec old(full.y.size());
    long double sum = 0;
    double floor = 0, best = -std::numeric_limits<double>::infinity();
    int pos = 0, first = 0, last = n;
    for (int i = 0; i < n; ++i) {
        long double g = 0;
        for (int j = 0; j < m; ++j) {
            const size_t a = size_t(i) * m + j;
            const double v = s.v[i] * p[j];
            old[a] = x.mean(s.lo+i, ions[j]);
            full.o[a] = std::max(old[a] - v, x.floor_at(s.lo+i, ions[j]));
            full.y[a] = x.y->get(s.lo+i, ions[j]);
            g += full.y[a] * std::log1p(v / full.o[a]) - v;
        }
        sum += 2. * double(g) / x.phi;
        const double total = double(sum);
        if (total - floor > best) {
            first = pos;
            last = i + 1;
            best = total - floor;
        }
        if (total < floor) {
            floor = total;
            pos = i + 1;
        }
    }
    if (first == 0 && last == n) return false;
    Window w(last - first, m);
    std::copy_n(full.o.begin() + size_t(first)*m, w.o.size(), w.o.begin());
    std::copy_n(full.y.begin() + size_t(first)*m, w.y.size(), w.y.begin());
    Vec t(x.t.begin()+s.lo, x.t.begin()+s.end());
    Vec h(s.v.begin()+first, s.v.begin()+last);
    double gain = 0;
    const Vec fit = w.update(Vec(t.begin()+first, t.begin()+last), p, h, x.phi, price, gain);
    if (!(logcon_counts::maximum(fit) > 0)) return false;
    Vec next(n);
    std::copy(fit.begin(), fit.end(), next.begin()+first);
    long double delta = 0;
    for (int j = 0; j < m; ++j)
        for (int i = 0; i < n; ++i) {
            const size_t a = size_t(i)*m + j;
            full.o[a] += next[i]*p[j];
            delta += loss_delta(full.y[a], old[a], full.o[a]);
        }
    const int df = logcon_counts::face(t, next) - logcon_counts::face(t, s.v);
    if (!(2. / x.phi * double(delta) + price * df < -1e-5)) return false;
    if (x.local) x.local->invalidate();
    else for (int i = 0; i < n; ++i)
        for (int j = 0; j < m; ++j)
            x.mu->put(s.lo+i, ions[j], full.o[size_t(i)*m+j]);
    s.replace(s.lo, next);
    return true;
}

// [[Rcpp::export]]
int disk_refit_intervals(List data, NumericMatrix spectra, double price, int threads) {
    View p(spectra);
    auto samples = local_samples(data, p);
    std::vector<std::vector<int>> ions(p.rows);
    std::vector<Vec> signatures(p.rows);
    for (int j = 0; j < p.cols; ++j)
        for (int k = 0; k < p.rows; ++k)
            if (p(k,j) > 0) {
                ions[k].push_back(j);
                signatures[k].push_back(p(k,j));
            }
    std::vector<int> accepted(samples.size());
    parallel_blocks(samples.size(), threads, [&](int si) {
        for (int k = 0; k < p.rows; ++k)
            if (trim_interval(samples[si], k, ions[k], signatures[k], price)) ++accepted[si];
    });
    return std::accumulate(accepted.begin(), accepted.end(), 0);
}

// A sample-specific spectrum is a proposal for a joint fit. It is never
// written to the model. Return candidates in sample and factor order.
// [[Rcpp::export]]
List disk_spectral_offers(List data, NumericMatrix spectra, IntegerVector ids,
                          double price, int threads) {
    View p(spectra);
    auto samples = local_samples(data, p);
    auto active = indexes(ids);
    for (int k : active) if (k < 0 || k >= p.rows) stop("Invalid component index.");
    struct Offer { int k; double gain, mass; Vec q; };
    std::vector<std::vector<Offer>> out(samples.size());
    parallel_blocks(samples.size(), threads, [&](int si) {
        auto &x = samples[si];
        for (int k : active) {
            const auto &s = x.h->cols[k];
            const int n = s.v.size();
            if (!n) continue;
            const int m = p.cols;
            Vec y(size_t(n)*m), off(y.size()), mu(y.size()), h(n), q(m);
            for (int i = 0; i < n; ++i) {
                h[i] = s.v[i] / x.phi;
                for (int j = 0; j < m; ++j) {
                    const size_t a = size_t(j)*n+i;
                    mu[a] = x.mean(s.lo+i, j);
                    y[a] = x.y->get(s.lo+i, j);
                    off[a] = std::max(mu[a] - s.v[i]*p(k,j), x.floor_at(s.lo+i, j));
                }
            }
            const double total = std::accumulate(h.begin(), h.end(), 0.);
            Vec response(n), offset(n);
            long double gain = 0, mass = 0;
            int df = -1;
            for (int j = 0; j < m; ++j) {
                const size_t start = size_t(j)*n;
                for (int i = 0; i < n; ++i) {
                    response[i] = y[start+i] / x.phi;
                    offset[i] = off[start+i] / x.phi;
                }
                q[j] = logcon_counts::solve_ion(response.data(), offset.data(), h.data(),
                                               n, total, p(k,j), price, false).value;
                if (q[j] > 0) ++df;
                mass += q[j];
                for (int i = 0; i < n; ++i)
                    gain += loss_delta(y[start+i], off[start+i] + s.v[i]*q[j], mu[start+i]);
            }
            const double change = 2. / x.phi * double(gain) - price * df;
            if (mass > 0 && change > 0) {
                for (double &v : q) v /= double(mass);
                out[si].push_back({k+1, change, double(mass), std::move(q)});
            }
        }
    });
    size_t size = 0;
    for (const auto &v : out) size += v.size();
    List ans(size);
    size_t at = 0;
    for (size_t si = 0; si < out.size(); ++si)
        for (const auto &item : out[si])
            ans[at++] = List::create(_["si"] = int(si+1), _["k"] = item.k, _["gain"] = item.gain,
                                     _["ratio"] = item.mass, _["q"] = item.q);
    return ans;
}

#include "rank_one_bound.h"
#include "fusion_bound.h"

// Apply the existing two-by-two test directly to the compact spans.
// The caller holds the three owning external pointers for the whole sweep.
// No speculative mutation and no change to the original price.
// [[Rcpp::export]]
bool mapped_excludes_fusion(List views, NumericMatrix p, int left, int right,
                            IntegerVector channels, double price) {
    const int m=channels.size();
    if (m<2 || price<0) return false;
    if(left<1||right<1||left>p.nrow()||right>p.nrow())stop("Invalid component");
    --left;--right;
    std::array<long double,4> count{}, fixed{};
    long double budget=2.L*m*price, longest=1;
    int blocks=0;
    for(int j:channels)if(j<1||j>p.ncol())stop("Invalid channel");
    // Bound the old degrees of freedom by the actual nonzero counts.
    long double cap=0;
    for(int col:channels)cap+=(long double)price*((p(left,col-1)>0.)+(p(right,col-1)>0.));
    Vec u,v;
    for(SEXP entry:views){
        List item(entry);
        XPtr<Profiles> h((SEXP)item[0]);
        const Span& a=h->cols.at(left);
        const Span& b=h->cols.at(right);
        if(a.v.empty() && b.v.empty()) continue;
        const int hi=std::max(a.v.empty()?0:a.end(),b.v.empty()?0:b.end());
        int lo=std::min(a.v.empty()?hi:a.lo,b.v.empty()?hi:b.lo);
        int n=hi-lo;
        ++blocks;
        XPtr<Tiles> y((SEXP)item[1]);
        const double phi=as<double>(item[3]);
        if (!y->mapped || y->n!=h->n || y->m!=p.ncol())
            stop("Incompatible observation matrix");
        // Retain the fast lower bound when the fitted mean is implicit.
        // At most the intersecting time window and selected ions are needed.
        SEXP model=item[2];
        const double *prediction=nullptr;
        Vec scratch;
        if (Rf_isEnvironment(model)) {
            stream_fit::Source view{Environment(model)};
            if (view.n!=h->n || view.m!=p.ncol()) stop("Incompatible reconstruction");
            scratch.resize(static_cast<size_t>(n)*m);
            view.render(nullptr,scratch.data(),lo,n,0,m,INTEGER(channels));
        } else {
            XPtr<Tiles> mu(model);
            if (!mu->mapped || mu->n!=h->n || mu->m!=p.ncol())
                stop("Incompatible mapped matrix");
            prediction=mu->mapped;
        }
        u.resize(n);v.resize(n);
        int nnz=0;
        for(int i=0;i<n;++i){
            u[i]=a.get(lo+i);v[i]=b.get(lo+i);
            nnz+=(u[i]>0.)+(v[i]>0.);
        }
        cap+=(long double)price*nnz;
        longest=std::max(longest,(long double)n*m);
        budget+=price*(2.L*n+4.L);
        double pearson=0, above=0;
        size_t local=0;
        for(int col:channels){
            int j=col-1;
            double first=p(left,j),second=p(right,j);
            int side=first<second;
            const size_t start=(size_t)j*h->n+lo;
            const double *obs=y->mapped+start;
            const double *mean=prediction ? prediction+start : scratch.data()+local;
            local+=n;
            double yy[2]={},oo[2]={};
            for(int i=0;i<n;++i){
                const int g=u[i]<v[i];
                yy[g]+=obs[i];
                oo[g]+=std::max(1e-8,mean[i]-(u[i]*first+v[i]*second));
                double e=obs[i]-mean[i];
                double chi=e*e/mean[i];
                pearson+=chi;
                // For y >= mu, d(y,mu) <= (y-mu)^2/mu.
                if(e>0)above+=chi;
            }
            for(int g=0;g<2;++g){
                count[2*g+side]+=yy[g]/phi;
                fixed[2*g+side]+=oo[g]/phi;
            }
        }
        budget+=2.L*pearson/phi;
        cap+=(2.L*pearson-above)/phi;
    }
    if(!blocks||rank_one_excluded(count,fixed,budget,longest,blocks,m))return true;
    if(rank_one_excluded(count,fixed,cap,longest,blocks,m))return true;
    return fusion_screen::impossible(count,fixed,cap,longest,blocks,m);
}
