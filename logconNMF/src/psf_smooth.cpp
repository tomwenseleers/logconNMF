#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <L0glm/scalar_families.h>
using namespace Rcpp;

namespace {
std::vector<double> concave_majorant(const NumericVector& value) {
  const int n=value.size();std::vector<int> knots;std::vector<double> out(n);
  for(int i=0;i<n;++i) {
    knots.push_back(i);
    while(knots.size()>2) {
      const int k=knots.size(),a=knots[k-3],b=knots[k-2],c=knots[k-1];
      if((value[b]-value[a])/(b-a)>=(value[c]-value[b])/(c-b))break;
      knots[k-2]=c;knots.pop_back();
    }
  }
  for(size_t j=1;j<knots.size();++j) {
    const int a=knots[j-1],b=knots[j];
    for(int i=a;i<b;++i)out[i]=value[a]+(value[b]-value[a])*(i-a)/(b-a);
  }
  if(n)out[n-1]=value[n-1];
  return out;
}
}

// Weighted log-profile least squares with roughness and concavity constraints.
// ADMM uses one banded Cholesky factorization; every iteration is linear in n.
// [[Rcpp::export]]
List logconc_quadratic_cpp(NumericVector target,NumericVector weights,double smooth=0,
                    int maxit=2000,double tol=1e-8) {
  const int n=target.size(),q=n-2;
  if(n<3||weights.size()!=n||!std::isfinite(smooth)||smooth<0||maxit<1||tol<=0)
    stop("Invalid log-concave smoothing controls.");
  double wsum=0;
  for(int i=0;i<n;++i) {
    if(!std::isfinite(target[i])||!std::isfinite(weights[i])||weights[i]<=0)
      stop("Finite working targets and positive weights are required.");
    wsum+=weights[i];
  }
  std::vector<double> w(n),v(n),rhs(n),z(n),u(q),dual(q,0),uold(q),
    diag(n),sub1(n,0),sub2(n,0),ld(n),inv_ld(n),l1(n),l2(n),forward(n),box(n),box_dual(n,0);
  const double rho=1,penalty=smooth+rho;
  for(int i=0;i<n;++i) {
    w[i]=weights[i]*n/wsum;v[i]=target[i];
    z[i]=v[i];diag[i]=w[i]+rho;box[i]=std::max(-600.,v[i]);
  }
  for(int j=0;j<q;++j) {
    diag[j]+=penalty;diag[j+1]+=4*penalty;diag[j+2]+=penalty;
    sub1[j+1]-=2*penalty;sub1[j+2]-=2*penalty;sub2[j+2]+=penalty;
    u[j]=std::min(0.,v[j]-2*v[j+1]+v[j+2]);
  }
  for(int i=0;i<n;++i) {
    l2[i]=i>=2?sub2[i]*inv_ld[i-2]:0;
    l1[i]=i>=1?(sub1[i]-(i>=2?l2[i]*l1[i-1]:0))*inv_ld[i-1]:0;
    ld[i]=std::sqrt(diag[i]-l1[i]*l1[i]-l2[i]*l2[i]);
    if(!std::isfinite(ld[i])||ld[i]<=0)stop("Smoothing factorization failed.");
    inv_ld[i]=1.0/ld[i];
  }
  std::vector<double> wv(n);
  for(int i=0;i<n;++i)wv[i]=w[i]*v[i];
  int iteration=0;double primal=0,residual=0;
  for(;iteration<maxit;++iteration) {
    for(int i=0;i<n;++i)rhs[i]=wv[i]+rho*(box[i]-box_dual[i]);
    for(int j=0;j<q;++j) {
      const double a=rho*(u[j]-dual[j]);rhs[j]+=a;rhs[j+1]-=2*a;rhs[j+2]+=a;
    }
    for(int i=0;i<n;++i)forward[i]=(rhs[i]-(i?l1[i]*forward[i-1]:0)-
      (i>=2?l2[i]*forward[i-2]:0))*inv_ld[i];
    for(int i=n-1;i>=0;--i)z[i]=(forward[i]-(i+1<n?l1[i+1]*z[i+1]:0)-
      (i+2<n?l2[i+2]*z[i+2]:0))*inv_ld[i];
    primal=0;residual=0;
    for(int i=0;i<n;++i) {
      const double old=box[i];box[i]=std::max(-600.,z[i]+box_dual[i]);
      box_dual[i]+=z[i]-box[i];primal=std::max(primal,std::abs(z[i]-box[i]));
      residual=std::max(residual,rho*std::abs(box[i]-old));
    }
    for(int j=0;j<q;++j) {
      const double d=z[j]-2*z[j+1]+z[j+2];const double old_u=u[j];u[j]=std::min(0.,d+dual[j]);
      dual[j]+=d-u[j];primal=std::max(primal,std::abs(d-u[j]));
      residual=std::max(residual,rho*std::abs(u[j]-old_u));
    }
    if(primal<tol&&residual<tol){++iteration;break;}
    if(iteration%100==0)checkUserInterrupt();
  }
  NumericVector h(n),logfit(n);double top=*std::max_element(z.begin(),z.end()),sum=0;
  for(int i=0;i<n;++i){h[i]=std::exp(z[i]-top);logfit[i]=z[i];sum+=h[i];}
  for(int i=0;i<n;++i)h[i]/=sum;
  return List::create(_["h"]=h,_["logfit"]=logfit,_["iterations"]=iteration,
    _["converged"]=(primal<tol&&residual<tol),_["primal"]=primal,_["dual"]=residual);
}

// Original observation likelihood; the exponential parameterizes the profile.
// [[Rcpp::export]]
List logconc_profile_cpp(NumericMatrix y,NumericMatrix mean,NumericVector profile,
  NumericVector spectrum,int family,NumericVector phi,NumericVector theta,
  NumericVector weights,int full_n,int first=0,int maxit=12,double censor=.5,
  NumericVector ridge=NumericVector::create(0),NumericVector prior=NumericVector::create(0)) {
  const int n=y.nrow(),m=y.ncol();
  if(mean.nrow()!=n||mean.ncol()!=m||profile.size()!=n||spectrum.size()!=m||
     full_n<first+n||first<0||maxit<1||
     !(weights.size()==1||weights.size()==full_n||weights.size()==full_n*m)||
     !(phi.size()==1||phi.size()==m)||!(theta.size()==1||theta.size()==m)||
     !(ridge.size()==1||ridge.size()==n)||!(prior.size()==1||prior.size()==n))
    stop("Invalid log-concave profile dimensions.");
  auto weight=[&](int i,int j){return weights[weights.size()==1?0:first+i+(weights.size()==full_n?0:full_n*j)];};
  auto dispersion=[&](int j){return phi[phi.size()==1?0:j];};
  auto shape=[&](int j){return theta[theta.size()==1?0:j];};
  NumericVector h=clone(profile),eta(n),information(n),target(n);
  for(int i=0;i<n;++i)if(!std::isfinite(h[i])||h[i]<=0)stop("A profile needs positive finite support.");
  std::vector<int> active;
  for(int j=0;j<m;++j) {
    if(!std::isfinite(spectrum[j])||spectrum[j]<0)stop("Spectra must be nonnegative.");
    if(spectrum[j]>0)active.push_back(j);
  }
  const int na=(int)active.size();
  // Precompute active-channel rest, y, w in contiguous channel-major layout;
  // zero-spectrum channels contribute a constant offset to the objective.
  std::vector<double> rest_act((size_t)n*na), y_act((size_t)n*na), w_act((size_t)n*na);
  std::vector<double> sp_act(na), phi_act(na), th_act(na);
  for(int a=0;a<na;++a) {
    const int j=active[a];
    sp_act[a]=spectrum[j];phi_act[a]=dispersion(j);th_act[a]=shape(j);
    const size_t off=(size_t)n*a;
    for(int i=0;i<n;++i) {
      y_act[off+i]=y(i,j);
      w_act[off+i]=weight(i,j);
      rest_act[off+i]=std::max(0.,mean(i,j)-profile[i]*sp_act[a]);
    }
  }
  long double const_loss=0;
  for(int j=0;j<m;++j)if(spectrum[j]==0) {
    const double pj=dispersion(j), tj=shape(j);
    for(int i=0;i<n;++i) {
      const double wij=weight(i,j);
      if(wij>0)const_loss+=wij*L0glmScalar::terms(y(i,j),mean(i,j),family,pj,tj,censor).loss;
    }
  }
  auto objective=[&](const NumericVector& value) {
    long double total=const_loss;
    for(int a=0;a<na;++a) {
      const double sa=sp_act[a], pa=phi_act[a], ta=th_act[a];
      const size_t off=(size_t)n*a;
      for(int i=0;i<n;++i) {
        const double wij=w_act[off+i];
        if(wij>0) {
          const double mu=rest_act[off+i]+value[i]*sa;
          total+=wij*L0glmScalar::terms(y_act[off+i],mu,family,pa,ta,censor).loss;
        }
      }
    }
    for(int i=0;i<n;++i) {
      const double a=ridge[ridge.size()==1?0:i],b=prior[prior.size()==1?0:i];
      total+=.5*a*(value[i]-b)*(value[i]-b);
    }
    return (double)total;
  };
  const double initial=objective(h);double loss=initial;int iteration=0;
  std::vector<double> history;
  for(;iteration<maxit;++iteration) {
    double maximum=0;
    NumericVector gradient(n);
    std::vector<long double> g_acc(n,0.0L), I_acc(n,0.0L);
    for(int a=0;a<na;++a) {
      const double sa=sp_act[a], pa=phi_act[a], ta=th_act[a];
      const size_t off=(size_t)n*a;
      for(int i=0;i<n;++i) {
        const double wij=w_act[off+i];
        if(wij>0) {
          const double sig=h[i]*sa;
          const double mu=rest_act[off+i]+sig;
          const auto d=L0glmScalar::derivatives(y_act[off+i],std::max(mu,L0glmScalar::tiny),
            family,pa,ta,censor);
          g_acc[i]+=wij*sig*d.gradient;
          I_acc[i]+=wij*sig*sig*d.information;
        }
      }
    }
    for(int i=0;i<n;++i) {
      eta[i]=std::log(h[i]);
      const double a=ridge[ridge.size()==1?0:i],b=prior[prior.size()==1?0:i];
      gradient[i]=(double)g_acc[i]+a*h[i]*(h[i]-b);
      information[i]=(double)I_acc[i]+a*h[i]*h[i];maximum=std::max(maximum,information[i]);
    }
    if(!(maximum>0))break;
    for(int i=0;i<n;++i) {
      information[i]+=std::max(1e-12,maximum*1e-7);
      target[i]=eta[i]-gradient[i]/information[i];
    }
    NumericVector proposed;
    if(n>=3) {
      List fit=logconc_quadratic_cpp(target,information,0,2000,1e-7);
      proposed=fit["logfit"];
    } else proposed=target;
    const auto feasible=concave_majorant(proposed);
    NumericVector candidate(n);bool accepted=false;double change=0;
    for(int half=0;half<=25;++half) {
      const double fraction=std::ldexp(1.,-half);
      bool finite=true;
      for(int i=0;i<n;++i) {candidate[i]=std::exp(eta[i]+fraction*(feasible[i]-eta[i]));
        finite=finite&&std::isfinite(candidate[i])&&candidate[i]>0;}
      if(!finite)continue;
      const double value=objective(candidate);
      if(std::isfinite(value)&&value<=loss+1e-9) {
        for(int i=0;i<n;++i)change=std::max(change,std::abs(candidate[i]-h[i]));
        h=candidate;loss=value;accepted=true;break;
      }
    }
    if(!accepted)break;
    history.push_back(loss);double size=0;for(double a:h)size=std::max(size,a);
    if(change<1e-8*std::max(1.,size)){++iteration;break;}
    checkUserInterrupt();
  }
  return List::create(_["profile"]=h,_["initial_loss"]=initial,_["loss"]=loss,
    _["iterations"]=iteration,_["history"]=wrap(history));
}
