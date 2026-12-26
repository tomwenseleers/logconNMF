#define EIGEN_DONT_PARALLELIZE
#include <RcppEigen.h>
#include "scalar_families.h"
#include "nuisance.h"
#include <set>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::plugins(openmp)]]
using namespace Rcpp;

// Fisher scoring on a linear-interpolated concave log profile. A small dual
// nonnegative QP enforces the slope inequalities; likelihood is original scale.
// [[Rcpp::export]]
List slcn_log_profile(NumericMatrix y,NumericMatrix mean,NumericVector profile,
 NumericVector spectrum,int family,NumericVector phi,NumericVector theta,
 NumericVector weights,int full_n,int first=0,int maxit=4,double censor=.5,
 int q=128,int nthreads=1,int apex_lo=-1,int apex_hi=-1,int mode=2,
 Nullable<NumericVector> time=R_NilValue,Nullable<NumericVector> exposure=R_NilValue) {
  const int n=y.nrow(),m=y.ncol();q=std::min(n,q);
  const bool smooth=mode==0,whole=mode!=1;
  NumericVector t(n),e(n,1.);
  for(int i=0;i<n;++i)t[i]=i;
  if(time.isNotNull())t=as<NumericVector>(time);
  if(exposure.isNotNull())e=as<NumericVector>(exposure);
  if(t.size()!=n||e.size()!=n)stop("Time and exposure must match the profile length.");
  for(int i=0;i<n;++i)if(!std::isfinite(t[i])||(i&&t[i]<=t[i-1])||
     !std::isfinite(e[i])||e[i]<=0)stop("Time must increase and exposure must be positive.");
  if(mode==1&&time.isNotNull())stop("Use an absolute shape mode with explicit time coordinates.");
  if(n<3||q<3||first<0||maxit<0||nthreads<1||family<0||family>7||mode<0||mode>2||
     mean.nrow()!=n||mean.ncol()!=m||profile.size()!=n||spectrum.size()!=m||
     full_n<first+n||!(weights.size()==1||weights.size()==full_n||weights.size()==full_n*m)||
     !(phi.size()==1||phi.size()==m)||!(theta.size()==1||theta.size()==m))
    stop("Invalid log-profile inputs.");
  for(double a:profile)if(!std::isfinite(a)||a<=0)stop("Positive finite profile required.");
  const auto nw=weights.size(),np=phi.size(),nt=theta.size();
  const double *wp=weights.begin(),*pp=phi.begin(),*tp=theta.begin();
  const double *yp=y.begin(),*mp=mean.begin(),*sp=spectrum.begin(),*ep=e.begin(),*initial=profile.begin();
  std::vector<int> active;
  for(int j=0;j<m;++j)if(sp[j]>0)active.push_back(j);
  auto w=[&](int i,int j){return wp[nw==1?0:first+i+(nw==full_n?0:full_n*j)];};
  auto p=[&](int j){return pp[np==1?0:j];};
  auto th=[&](int j){return tp[nt==1?0:j];};
  std::vector<int> knots;Eigen::MatrixXd C,D;bool lo=false,hi=false;
  std::vector<int> c_left;std::vector<double> c_w0,c_w1;
  if(smooth) {
    // Integrating nonnegative, piecewise-constant curvature twice gives a
    // smooth concave log profile. The intercept and slope remain unrestricted.
    C.resize(n,q);const int J=q-2;
    for(int i=0;i<n;++i) {
      const double x=(t[i]-t[0])/(t[n-1]-t[0]);C(i,0)=1;C(i,1)=x;
      for(int j=0;j<J;++j) {
        const double a=std::max(0.,x-(double)j/J),b=std::max(0.,x-(double)(j+1)/J);
        C(i,j+2)=-.5*(a*a-b*b);
      }
    }
    for(int j=0;j<q;++j)C.col(j)/=C.col(j).norm();
  } else {
  std::set<int> index;const int regular=std::max(3,q/3);
  for(int j=0;j<regular;++j) index.insert((int)std::round((double)j*(n-1)/(regular-1)));
  {
    double total=0;for(double a:profile)total+=a;
    int i=0;double cumulative=profile[0];
    const int by_mass=q/3;
    for(int j=1;j<by_mass;++j) {
      const double target=total*j/by_mass;
      while(i<n-1&&cumulative<target)cumulative+=profile[++i];
      index.insert(i);
    }
    // Include current sharp curvature points so an existing kink can relax.
    std::vector<std::pair<double,int>> curvature;curvature.reserve(n);double peak=0;
    for(int j=1;j<n-1;++j) {
      double a=std::max(0.,-std::log(profile[j-1])+2*std::log(profile[j])-std::log(profile[j+1]));
      curvature.push_back({a,j});peak=std::max(peak,a);
    }
    std::sort(curvature.begin(),curvature.end(),[](const auto& a,const auto& b){return a.first>b.first;});
    int significant=0;for(const auto& a:curvature)if(a.first>std::max(1e-9,peak*1e-3))++significant;
    const int limit=significant<=q/2?significant:q/3;
    for(int j=0;j<limit;++j)index.insert(curvature[j].second);
  }
  lo=apex_lo>0&&apex_lo<n;hi=apex_hi>=0&&apex_hi<n-1;
  if(lo){index.insert(apex_lo-1);index.insert(apex_lo);}
  if(hi){index.insert(apex_hi);index.insert(apex_hi+1);}
  knots.assign(index.begin(),index.end());q=knots.size();
  c_left.resize(n);c_w0.resize(n);c_w1.resize(n);
  int left=0;
  for(int i=0;i<n;++i) {
    while(left<q-2&&i>knots[left+1])++left;
    const double fraction=(t[i]-t[knots[left]])/(t[knots[left+1]]-t[knots[left]]);
    c_left[i]=left;c_w0[i]=1.0-fraction;c_w1[i]=fraction;
  }
  D=Eigen::MatrixXd::Zero(q-2+lo+hi,q);
  for(int j=0;j<q-2;++j) {
    const double a=1.0/(t[knots[j+1]]-t[knots[j]]),b=1.0/(t[knots[j+2]]-t[knots[j+1]]);
    D(j,j)=a;D(j,j+1)=-a-b;D(j,j+2)=b;D.row(j)/=D.row(j).norm();
  }
  int next_constraint=q-2;
  auto set_c_diff=[&](int row_idx,int i1,int i2) {
    D(row_idx,c_left[i1])+=c_w0[i1];D(row_idx,c_left[i1]+1)+=c_w1[i1];
    D(row_idx,c_left[i2])-=c_w0[i2];D(row_idx,c_left[i2]+1)-=c_w1[i2];
    D.row(row_idx)/=D.row(row_idx).norm();
  };
  if(lo){set_c_diff(next_constraint,apex_lo-1,apex_lo);++next_constraint;}
  if(hi){set_c_diff(next_constraint,apex_hi+1,apex_hi);}
  }
  Eigen::SparseMatrix<double> sparse_D;
  if(!smooth)sparse_D=D.sparseView();
  Eigen::VectorXd previous_qp;
  const int na=(int)active.size();
  const bool poisson=(family==1||family==2);
  // Pack active channels row-major (n x na) so scan-level loops are contiguous in L1/L2 cache.
  std::vector<double> y_act((size_t)n*na),rest_act((size_t)n*na),w_act((size_t)n*na);
  std::vector<double> sp_act(na),phi_act(na),inv_s_act(na),th_act(na);
  for(int a=0;a<na;++a) {
    const int j=active[a];
    sp_act[a]=sp[j];phi_act[a]=p(j);inv_s_act[a]=(family==2)?(1.0/phi_act[a]):1.0;th_act[a]=th(j);
  }
  for(int i=0;i<n;++i) {
    const size_t row_off=(size_t)i*na;
    const double e_init=ep[i]*initial[i];
    for(int a=0;a<na;++a) {
      const int j=active[a];
      const size_t src=(size_t)n*j+i;
      y_act[row_off+a]=yp[src];
      rest_act[row_off+a]=std::max(0.,mp[src]-e_init*sp_act[a]);
      w_act[row_off+a]=w(i,j);
    }
  }
  NumericVector h=clone(profile);
  Eigen::VectorXd eta(n),gradient(n),information(n),target(n),W(n);
  for(int i=0;i<n;++i) {
    if(!std::isfinite(h[i])||h[i]<=0)stop("Positive finite profile required.");
    eta[i]=std::log(h[i]);
  }
  const bool use_omp=(nthreads>1 && (family<=3 || family==7) && (double)n*na>=8192.0);
  auto change=[&](const NumericVector& old,const NumericVector& next) {
    std::vector<double> sums(n);const double *old_data=old.begin(),*next_data=next.begin();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nthreads) if(use_omp)
#endif
    for(int i=0;i<n;++i) {
      const size_t row_off=(size_t)i*na;
      const double *yi=y_act.data()+row_off,*ri=rest_act.data()+row_off,*wi=w_act.data()+row_off;
      const double eo=ep[i]*old_data[i], en=ep[i]*next_data[i];
      long double sum=0;
      if(poisson) {
        for(int a=0;a<na;++a)if(wi[a]>0) {
          const double sa=sp_act[a], om=ri[a]+eo*sa, nm=ri[a]+en*sa;
          if(om==nm)continue;
          const double yv=yi[a];
          if(yv==0.0) {
            sum+=wi[a]*2.0*(nm-om)*inv_s_act[a];
          } else if(nm<=0.0||!std::isfinite(nm)) {
            sum=R_PosInf;break;
          } else {
            const double diff=nm-om, rel=diff/om;
            const double lr=std::abs(rel)<0.5?std::log1p(rel):std::log(nm/om);
            sum+=wi[a]*2.0*(diff-yv*lr)*inv_s_act[a];
          }
        }
      } else {
        for(int a=0;a<na;++a)if(wi[a]>0)
          sum+=wi[a]*logconScalar::change(yi[a],ri[a]+eo*sp_act[a],
            ri[a]+en*sp_act[a],family,phi_act[a],th_act[a],censor);
      }
      sums[i]=(double)sum;
    }
    long double sum=0;for(double a:sums)sum+=a;return (double)sum;
  };
  std::vector<double> history;double residual=0;
  std::vector<double> gd,ge,ldl_d,ldl_l;
  for(int iteration=0;iteration<maxit;++iteration) {const double* hp=h.begin();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nthreads) if(use_omp)
#endif
    for(int i=0;i<n;++i) {
      const size_t row_off=(size_t)i*na;
      const double *yi=y_act.data()+row_off,*ri=rest_act.data()+row_off,*wi=w_act.data()+row_off;
      const double eh=ep[i]*hp[i];
      long double g=0,I=0;
      if(poisson) {
        for(int a=0;a<na;++a)if(wi[a]>0) {
          const double signal=eh*sp_act[a], mu=std::max(1e-15,ri[a]+signal);
          const double scale=wi[a]*inv_s_act[a];
          const double ratio=signal/mu;
          g+=scale*(signal-yi[a]*ratio);
          I+=scale*signal*ratio;
        }
      } else {
        for(int a=0;a<na;++a)if(wi[a]>0) {
          const double signal=eh*sp_act[a],mu=std::max(1e-15,ri[a]+signal);
          const auto d=logconScalar::derivatives(yi[a],mu,family,phi_act[a],th_act[a],censor);
          g+=wi[a]*signal*d.gradient;I+=wi[a]*signal*signal*d.information;
        }
      }
      gradient[i]=(double)g;information[i]=(double)I;
    }
    const double top=information.maxCoeff();if(!(top>0))break;
    for(int i=0;i<n;++i) {
      W[i]=information[i]/top+1e-8;
      target[i]=(whole?eta[i]:0)-gradient[i]/(smooth?std::max(information[i],top*1e-8):(information[i]+top*1e-8));
    }
    Eigen::VectorXd proposed;
    if(smooth) {
      Eigen::MatrixXd G=C.transpose()*W.asDiagonal()*C;
      G.diagonal().array()+=std::max(1e-12,1e-10*G.diagonal().maxCoeff());
      Eigen::VectorXd rhs=C.transpose()*W.asDiagonal()*target;
      std::vector<char> bounds(q,1);bounds[0]=bounds[1]=0;
      previous_qp=logcon::nuisance_qp(G,rhs,bounds,true,
        previous_qp.size()?&previous_qp:nullptr);
      proposed=C*previous_qp;
    } else {
      // C has 2 adjacent nonzeros per row -> G = C^T W C is strictly tridiagonal.
      // Assemble and factor G via O(q) tridiagonal LDL^T instead of sparse Cholesky.
      gd.assign(q,0.0);ge.assign(q-1,0.0);
      Eigen::VectorXd rhs=Eigen::VectorXd::Zero(q);
      for(int i=0;i<n;++i) {
        const int l=c_left[i];const double wi=W[i], a0=c_w0[i], a1=c_w1[i];
        gd[l]+=wi*a0*a0;gd[l+1]+=wi*a1*a1;ge[l]+=wi*a0*a1;
        const double wt=wi*target[i];
        rhs[l]+=wt*a0;rhs[l+1]+=wt*a1;
      }
      double gmax=0.0;for(int j=0;j<q;++j)gmax=std::max(gmax,gd[j]);
      const double jitter=std::max(1e-12,1e-10*gmax);
      for(int j=0;j<q;++j)gd[j]+=jitter;
      ldl_d.resize(q);ldl_l.resize(q-1);
      ldl_d[0]=gd[0];
      if(!(ldl_d[0]>0)||!std::isfinite(ldl_d[0]))stop("Log-profile Gram failed.");
      for(int j=1;j<q;++j) {
        ldl_l[j-1]=ge[j-1]/ldl_d[j-1];
        ldl_d[j]=gd[j]-ldl_l[j-1]*ge[j-1];
        if(!(ldl_d[j]>0)||!std::isfinite(ldl_d[j]))stop("Log-profile Gram failed.");
      }
      auto tri_solve=[&](Eigen::Ref<Eigen::VectorXd> x) {
        for(int j=1;j<q;++j)x[j]-=ldl_l[j-1]*x[j-1];
        for(int j=0;j<q;++j)x[j]/=ldl_d[j];
        for(int j=q-2;j>=0;--j)x[j]-=ldl_l[j]*x[j+1];
      };
      Eigen::VectorXd unconstrained=rhs;
      tri_solve(unconstrained);
      const int ncon=D.rows();
      Eigen::MatrixXd inverse_D=D.transpose();
      for(int col=0;col<ncon;++col)tri_solve(inverse_D.col(col));
      Eigen::MatrixXd dual_G=sparse_D*inverse_D;dual_G=(dual_G+dual_G.transpose()).eval()*.5;
      Eigen::VectorXd bound=Eigen::VectorXd::Zero(ncon);
      if(!whole)for(int j=0;j<q-2;++j) {
        const int k=knots[j+1];
        const double a=1.0/(t[knots[j+1]]-t[knots[j]]),b=1.0/(t[knots[j+2]]-t[knots[j+1]]);
        bound[j]=std::max(0.,-(eta[k-1]-2*eta[k]+eta[k+1]))/std::sqrt(a*a+(a+b)*(a+b)+b*b);
      }
      if(lo)bound[q-2]=-1e-6;
      if(hi)bound[q-2+lo]=-1e-6;
      Eigen::VectorXd dual_rhs=sparse_D*unconstrained-bound;
      Eigen::VectorXd multiplier=logcon::nuisance_qp(dual_G,dual_rhs,std::vector<char>(ncon,1),true,
        previous_qp.size()?&previous_qp:nullptr);
      previous_qp=multiplier;
      Eigen::VectorXd node=unconstrained-inverse_D*multiplier;
      residual=std::max(0.,(D*node-bound).maxCoeff());
      proposed.resize(n);
      for(int i=0;i<n;++i)proposed[i]=c_w0[i]*node[c_left[i]]+c_w1[i]*node[c_left[i]+1];
      if(!whole)proposed+=eta;
    }
    // Remove numerical inequality residuals on the full grid.
    if(!smooth) {
    std::vector<int> hull;
    for(int i=0;i<n;++i) {
      hull.push_back(i);
      while(hull.size()>2) {
        int k=hull.size(),a=hull[k-3],b=hull[k-2],c=hull[k-1];
        if((proposed[b]-proposed[a])/(t[b]-t[a])>=
           (proposed[c]-proposed[b])/(t[c]-t[b]))break;
        hull[k-2]=c;hull.pop_back();
      }
    }
    Eigen::VectorXd feasible=proposed;
    for(size_t j=1;j<hull.size();++j)for(int i=hull[j-1];i<=hull[j];++i) {
      const int a=hull[j-1],b=hull[j];
      feasible[i]=proposed[a]+(proposed[b]-proposed[a])*(t[i]-t[a])/(t[b]-t[a]);
    }
    proposed=feasible;
    }
    bool accepted=false;NumericVector next(n);double delta=0;
    for(int half=0;half<=(smooth?20:22);++half) {
      bool valid=true;const double fraction=std::ldexp(1.,-half);
      for(int i=0;i<n;++i) {
        const double value=eta[i]+fraction*(proposed[i]-eta[i]);
        if(value>600||value< -600||!std::isfinite(value)){valid=false;break;}
        next[i]=std::exp(value);
      }
      if(!valid)continue;
      delta=change(h,next);
      if(std::isfinite(delta)&&delta<=1e-7){accepted=true;break;}
    }
    if(!accepted)break;
    h=next;for(int i=0;i<n;++i)eta[i]=std::log(h[i]);history.push_back(delta);
    if(-delta<1e-6)break;
    checkUserInterrupt();
  }
  return List::create(_["profile"]=h,_["history"]=history,_["knots"]=knots,_["dual_residual"]=residual);
}
