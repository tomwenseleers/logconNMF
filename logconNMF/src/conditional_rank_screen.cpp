#include "rank_one_bound.h"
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
    return rank_one_excluded(counts,offset,budget,longest_sum,blocks.size(),ions);
}
