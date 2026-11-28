// Exact compiled counterpart of the R hazard likelihood/Adam update.
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
template<class T> void adam_step(T& x, const T& g, T& m, T& v, double lr, double t) {
 m=.9*m+.1*g; v=.999*v+.001*(g%g);
 x-=lr*(m/(1-std::pow(.9,t)))/(arma::sqrt(v/(1-std::pow(.999,t)))+1e-8);
}
// [[Rcpp::export]]
List hazard_epoch_cpp(List model, const arma::mat& X, const arma::mat& Y,
 const arma::mat& E, const arma::vec& W, const arma::mat& allowed,
 double lr, double drop, List opt, IntegerVector index) {
 RNGScope scope;
 arma::mat W1=as<arma::mat>(model["W1"]),W2=as<arma::mat>(model["W2"]);
 arma::rowvec b1=as<arma::vec>(model["b1"]).t(),time=as<arma::vec>(model["time"]).t();
 List om=opt["m"],ov=opt["v"];
 arma::mat m1=as<arma::mat>(om["W1"]),m2=as<arma::mat>(om["W2"]),v1=as<arma::mat>(ov["W1"]),v2=as<arma::mat>(ov["W2"]);
 arma::rowvec mb=as<arma::vec>(om["b1"]).t(),mt=as<arma::vec>(om["time"]).t(),vb=as<arma::vec>(ov["b1"]).t(),vt=as<arma::vec>(ov["time"]).t();
 double step=as<double>(opt["t"]);
 for(int begin=0;begin<index.size();begin+=64) {
  if(begin%4096==0)checkUserInterrupt();
  int n=std::min(64,(int)index.size()-begin);arma::uvec ids(n);
  for(int i=0;i<n;i++)ids[i]=index[begin+i]-1;
  arma::mat x=X.rows(ids),y=Y.rows(ids),ex=E.rows(ids);arma::vec w=W.elem(ids);
  arma::mat a=x*W1;a.each_row()+=b1;arma::mat mask(n,16,arma::fill::ones);
  if(drop>0)for(arma::uword j=0;j<mask.n_elem;j++)mask[j]=R::rbinom(1,1-drop)/(1-drop);
  arma::mat h=arma::clamp(a,0,arma::datum::inf)%mask,head=h*W2,g(n,39);
  double den[2]={0,0};
  for(int j=0;j<39;j++)for(int i=0;i<n;i++) {
   int task=j<28?0:1;double eta=head(i,task)+time[j];double p=eta>=0?1/(1+std::exp(-eta)):std::exp(eta)/(1+std::exp(eta));p=std::min(1-1e-8,std::max(1e-8,p));
   double survival=std::exp(ex(i,j)*std::log1p(-p));
   g(i,j)=w[i]*(y(i,j)==1?-ex(i,j)*p*survival/std::max(1-survival,1e-10):ex(i,j)*p);
   if(ex(i,j)>0)den[task]+=w[i];
  }
  g.cols(0,27)/=2*std::max(den[0],1e-10);g.cols(28,38)/=2*std::max(den[1],1e-10);
  arma::mat gh(n,2);gh.col(0)=arma::sum(g.cols(0,27),1);gh.col(1)=arma::sum(g.cols(28,38),1);
  arma::mat dh=(gh*W2.t())%mask%arma::conv_to<arma::mat>::from(a>0);
  arma::mat g1=x.t()*dh+.0001*W1,g2=(h.t()*gh+.0001*W2)%allowed;
  arma::rowvec gb=arma::sum(dh,0),gt=arma::sum(g,0);step++;
  adam_step(W1,g1,m1,v1,lr,step);adam_step(W2,g2,m2,v2,lr,step);adam_step(b1,gb,mb,vb,lr,step);adam_step(time,gt,mt,vt,lr,step);W2%=allowed;
 }
 return List::create(_["model"]=List::create(_["W1"]=W1,_["b1"]=NumericVector(b1.begin(),b1.end()),_["W2"]=W2,_["time"]=NumericVector(time.begin(),time.end())),_["opt"]=List::create(_["m"]=List::create(_["W1"]=m1,_["b1"]=NumericVector(mb.begin(),mb.end()),_["W2"]=m2,_["time"]=NumericVector(mt.begin(),mt.end())),_["v"]=List::create(_["W1"]=v1,_["b1"]=NumericVector(vb.begin(),vb.end()),_["W2"]=v2,_["time"]=NumericVector(vt.begin(),vt.end())),_["t"]=step));
}
