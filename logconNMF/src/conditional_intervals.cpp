// Exact interval queries used by the final support search.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <numeric>

// A balanced tree over the initial retention ordering. An accepted exchange
// can widen a band; node bounds are updated up to the root before the next
// query. Leaves need never move, and answers retain the reference ID order.
struct RetentionBands {
    int base=1;
    std::vector<int> leaf, id;
    std::vector<double> left,right;
    RetentionBands(Rcpp::NumericMatrix bands):leaf(bands.nrow()),id(bands.nrow()){
        std::iota(id.begin(),id.end(),0);
        std::stable_sort(id.begin(),id.end(),[&](int i,int j){return bands(i,0)<bands(j,0);});
        while(base<bands.nrow())base*=2;
        left.assign(2*base,R_PosInf);right.assign(2*base,R_NegInf);
        for(size_t i=0;i<id.size();++i){
            int node=base+i;
            leaf[id[i]]=node;left[node]=bands(id[i],0);right[node]=bands(id[i],1);
        }
        for(int j=base-1;j>0;--j)pull(j);
    }
    void pull(int j){left[j]=std::min(left[2*j],left[2*j+1]);right[j]=std::max(right[2*j],right[2*j+1]);}
    void collect(int j,double lo,double hi,std::vector<int>&out)const{
        if(left[j]>hi || right[j]<lo || left[j]>right[j])return;
        if(j>=base){out.push_back(id[j-base]+1);return;}
        collect(j*2,lo,hi,out);collect(j*2+1,lo,hi,out);
    }
};

// [[Rcpp::export]]
SEXP index_bands(Rcpp::NumericMatrix bands){
    return Rcpp::XPtr<RetentionBands>(new RetentionBands(bands),true);
}
// [[Rcpp::export]]
Rcpp::IntegerVector query_bands(SEXP ptr,double lo,double hi){
    Rcpp::XPtr<RetentionBands>b(ptr);std::vector<int> out;
    if(lo<=hi)b->collect(1,lo,hi,out);
    std::sort(out.begin(),out.end());return Rcpp::wrap(out);
}
// [[Rcpp::export]]
void update_bands(SEXP ptr,Rcpp::IntegerVector ids,Rcpp::NumericVector lo,Rcpp::NumericVector hi){
    Rcpp::XPtr<RetentionBands>b(ptr);
    for(int i=0;i<ids.size();++i){
        int j=b->leaf.at(ids[i]-1);b->left[j]=lo[i];b->right[j]=hi[i];
        for(j/=2;j>0;j/=2)b->pull(j);
    }
}

struct IntervalSets {
    std::vector<int> parent, size;
    IntervalSets(int n): parent(n),size(n,1) {std::iota(parent.begin(),parent.end(),0);}
    int root(int k) {
        while(parent[k]!=k) {parent[k]=parent[parent[k]];k=parent[k];}
        return k;
    }
    void join(int a,int b) {
        a=root(a); b=root(b);
        if(a==b)return;
        if(size[a]<size[b])std::swap(a,b);
        parent[b]=a;size[a]+=size[b];
    }
};

// The transitive closure is taken across all injections using the shared
// factor IDs. Touching finite intervals are connected in the reference.
// [[Rcpp::export]]
Rcpp::IntegerVector interval_region(Rcpp::List ranges, Rcpp::IntegerVector seeds) {
    if (!ranges.size()) {
        Rcpp::IntegerVector ordered=Rcpp::clone(seeds);
        std::sort(ordered.begin(),ordered.end());
        return ordered;
    }
    int k=Rcpp::as<Rcpp::NumericMatrix>(ranges[0]).nrow();
    IntervalSets sets(k);
    for (SEXP item:ranges) {
        Rcpp::NumericMatrix b(item);
        std::vector<int> live;
        for(int i=0;i<k;++i)if(std::isfinite(b(i,0)))live.push_back(i);
        std::sort(live.begin(),live.end(),[&](int i,int j){return b(i,0)<b(j,0);});
        int group=-1;double end=R_NegInf;
        for(int i:live){
            if(b(i,0)>end){group=i;end=b(i,1);}
            else {sets.join(group,i);end=std::max(end,b(i,1));}
        }
    }
    std::vector<char> active(k);
    for(int id:seeds)active[sets.root(id-1)]=true;
    std::vector<int> answer;
    for(int i=0;i<k;++i)if(active[sets.root(i)])answer.push_back(i+1);
    return Rcpp::wrap(answer);
}
