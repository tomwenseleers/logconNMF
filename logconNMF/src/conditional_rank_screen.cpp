#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

// A proposed common spectrum has rank at most one even after summing scans
// and ions into two groups each. Rule out an improvement only when every
// possible rank-one mean violates the ordinary deviance-plus-df budget.
// [[Rcpp::export]]
bool impossible_one_component(Rcpp::List blocks, Rcpp::NumericMatrix spectra, double price) {
    const int ions = spectra.ncol();
    if (spectra.nrow() != 2 || ions < 2 || price < 0) return false;
    std::vector<int> ion_group(ions);
    for (int j=0; j<ions; ++j) ion_group[j] = spectra(0,j) < spectra(1,j);
    std::array<long double,4> counts{}, offset{};
    long double budget = price*(2.0L*ions);
    long double longest_sum=1;
    for (SEXP item : blocks) {
        Rcpp::List b(item);
        Rcpp::NumericMatrix y=b["y"], old=b["old"], off=b["off"], h=b["h"];
        const int n=y.nrow();
        longest_sum=std::max(longest_sum,(long double)n*ions);
        const double phi=Rcpp::as<double>(b["phi"]);
        std::vector<int> row_group(n);
        budget += price*(2.0L*n+4.0L);
        for (int i=0; i<n; ++i) row_group[i] = h(i,0) < h(i,1) ? 2 : 0;
        const double *yp=REAL(y), *mp=REAL(old), *op=REAL(off);
        double pearson=0;
        for (int j=0; j<ions; ++j) {
            double observed[2]={}, nuisance[2]={};
            for (int i=0; i<n; ++i, ++yp, ++mp, ++op) {
                int g=row_group[i]/2;
                observed[g]+=*yp;
                nuisance[g]+=*op;
                const double residual=*yp-*mp;
                pearson+=residual*residual / *mp;
            }
            for (int g=0; g<2; ++g) {
                const int cell=2*g+ion_group[j];
                counts[cell]+=observed[g]/phi;
                offset[cell]+=nuisance[g]/phi;
            }
        }
        budget+=2.0L*pearson/phi;
    }
    if (!std::isfinite(budget)) return false;
    // Widen the necessary intervals to cover floating-point summation error.
    const long double margin=std::max(1e-9L,16.0L*std::numeric_limits<double>::epsilon()*
                                         (longest_sum+(long double)blocks.size()*ions+8));
    if(margin>=0.25L)return false;
    budget=(1+margin)*budget+1e-7L;
    std::array<long double,4> lower, upper;
    for (int i=0; i<4; ++i) {
        long double y=counts[i], o=offset[i], half=budget/2;
        long double slack=margin*(1+y+o);
        lower[i]=std::max(0.0L,y-std::sqrt(budget*y)-o-slack);
        upper[i]=y+half+std::sqrt(budget*y+half*half)-o+slack;
        if (upper[i]<0) return true;
    }
    return lower[0]*lower[3] > upper[1]*upper[2] ||
           lower[1]*lower[2] > upper[0]*upper[3];
}
