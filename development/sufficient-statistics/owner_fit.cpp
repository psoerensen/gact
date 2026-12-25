// Experimental R study adapter. Sampling and factor residual updates belong to gbayes.
#include <Rcpp.h>
#include <gbayes/multivariate.hpp>
#include <gbayes/factorized.hpp>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <unordered_set>
namespace {
std::vector<std::string> study_axis(SEXP labels,std::size_t expected,const char* context) {
  if(TYPEOF(labels)!=STRSXP||static_cast<std::size_t>(Rf_xlength(labels))!=expected)
    Rcpp::stop("Missing or inconsistent %s labels",context);
  Rcpp::CharacterVector values(labels);std::vector<std::string> out;
  std::unordered_set<std::string> seen;
  for(R_xlen_t i=0;i<values.size();++i) {
    if(Rcpp::CharacterVector::is_na(values[i]))Rcpp::stop("Missing %s label",context);
    auto label=Rcpp::as<std::string>(values[i]);
    if(label.empty()||!seen.insert(label).second)Rcpp::stop("Empty or duplicate %s label",context);
    out.push_back(std::move(label));
  }
  return out;
}
}
// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::export]]
Rcpp::List study_group_fit(Rcpp::NumericMatrix C,Rcpp::NumericMatrix S,Rcpp::NumericMatrix Q,
    double dimension,Rcpp::IntegerVector groups,Rcpp::List covariance,bool learn_groups=false,
    bool learn_residual=false,bool bayesr=false,int sweeps=200,int burnin=50,int seed=20261224,
    bool restricted=false) {
  using namespace Rcpp;
  const auto start=std::chrono::steady_clock::now();
  const auto f=static_cast<std::size_t>(C.nrow()),t=static_cast<std::size_t>(S.ncol());
  if(f==0||t<2||C.ncol()!=C.nrow()||S.nrow()!=C.nrow()||Q.nrow()!=S.ncol()||Q.ncol()!=S.ncol()||groups.size()!=C.nrow())stop("Shape mismatch");
  if(!std::isfinite(dimension)||dimension<=0||sweeps<=0||burnin<0||seed<0)
    stop("Dimension and sampling controls must be finite and valid");
  const auto features=study_axis(rownames(C),f,"C row"),traits=study_axis(colnames(S),t,"S trait");
  if(study_axis(colnames(C),f,"C column")!=features||study_axis(rownames(S),f,"S row")!=features||
      study_axis(rownames(Q),t,"Q row")!=traits||study_axis(colnames(Q),t,"Q column")!=traits)
    stop("Matrix axis labels/order differ");
  if(!std::all_of(Q.begin(),Q.end(),[](double value){return std::isfinite(value);}))stop("Q must be finite");
  gbayes::MultivariateStatistics statistics;
  statistics.marker_ids=features;statistics.trait_ids=traits;
  statistics.sampling_error_covariance.assign(t*t,0);for(std::size_t i=0;i<t;++i)statistics.sampling_error_covariance[i+i*t]=1;
  const auto common=gbayes::dense_cross_products(f,as<std::vector<double>>(C));
  for(std::size_t h=0;h<t;++h){gbayes::MultivariateProvider p;p.id=statistics.trait_ids[h];p.trait=h;
    p.statistics.cross_products=common;p.statistics.marker_ids=statistics.marker_ids;p.statistics.trait=p.id;
    p.statistics.effect_units="prepared gene-response / prepared annotation feature";p.statistics.provenance="Experimental cached sufficient statistics";
    p.statistics.score.assign(S.begin()+h*f,S.begin()+(h+1)*f);p.local_to_global.resize(f);
    for(std::size_t j=0;j<f;++j)p.local_to_global[j]=j;p.sample_size=dimension;statistics.providers.push_back(std::move(p));}
  auto group=std::make_shared<gbayes::GroupedMarkerCovariance>();group->partition.marker_ids=statistics.marker_ids;
  group->partition.group_ids=as<std::vector<std::string>>(covariance.names());
  for(auto g:groups){if(g<1||g>covariance.size())stop("Group index outside covariance list");group->partition.marker_group.push_back(g-1);}
  for(SEXP matrix:covariance){auto values=as<std::vector<double>>(matrix);if(values.size()!=t*t)stop("Group covariance extent differs");group->covariance.push_back(std::move(values));}
  gbayes::MultivariatePrior prior;prior.group_covariance=group;
  if(restricted){prior.patterns.push_back(gbayes::TraitPattern(t,0));prior.patterns.push_back(gbayes::TraitPattern(t,1));
    for(std::size_t h=0;h<t;++h){gbayes::TraitPattern p(t,0);p[h]=1;prior.patterns.push_back(std::move(p));}}
  else prior.patterns=gbayes::complete_trait_patterns(t);
  prior.pattern_weights.assign(prior.patterns.size(),.1/static_cast<double>(prior.patterns.size()-1));prior.pattern_weights[0]=.9;
  if(!restricted)for(std::size_t k=0;k<prior.patterns.size();++k){double weight=1;
    for(auto active:prior.patterns[k])weight*=active?.1:.9;prior.pattern_weights[k]=weight;}
  if(bayesr){prior.component_scales={.01,.1,1};prior.component_weights={1./3,1./3,1./3};}
  gbayes::MultivariateLearning learning;
  if(learn_groups)for(auto matrix:group->covariance){for(auto& x:matrix)x*=3;
    learning.group_covariance.push_back({static_cast<double>(t+4),matrix});}
  learning.pattern_weights=learn_groups;learning.component_weights=learn_groups&&bayesr;
  if(learn_groups){learning.pattern_prior_counts.assign(prior.patterns.size(),1);
    if(bayesr)learning.component_prior_counts.assign(3,1);}
  if(learn_residual){learning.sampling_error_covariance=true;learning.response_crossproduct=as<std::vector<double>>(Q);
    learning.sampling_likelihood_dimension=dimension;learning.sampling_error_prior.df=static_cast<double>(t+4);
    learning.sampling_error_prior.scale.assign(t*t,0);for(std::size_t h=0;h<t;++h)learning.sampling_error_prior.scale[h+h*t]=3;}
  const auto first_seed=static_cast<std::uint32_t>(seed);
  gbayes::MultivariateControls control;control.chains.chain_seeds={first_seed,first_seed+1u};
  control.chains.sampling_sweeps=sweeps;control.chains.burnin=burnin;control.chains.threads=1;control.retain_pattern_probabilities=true;
  const auto ready=std::chrono::steady_clock::now();const auto fit=gbayes::fit_multivariate_mixture(statistics,prior,control,learning);
  NumericMatrix mean(f,t),variance(f,t),pip(f,t);
  for(std::size_t j=0;j<f;++j)for(std::size_t h=0;h<t;++h){mean(j,h)=fit.mean[j*t+h];variance(j,h)=fit.variance[j*t+h];pip(j,h)=fit.pip[j*t+h];}
  for(auto matrix:{mean,variance,pip})matrix.attr("dimnames")=List::create(statistics.marker_ids,statistics.trait_ids);
  double pip_range=0;for(std::size_t i=0;i<f*t;++i)pip_range=std::max(pip_range,std::abs(fit.chains[0].pip[i]-fit.chains[1].pip[i]));
  return List::create(_["mean"]=mean,_["variance"]=variance,_["pip"]=pip,_["any_pip"]=fit.any_pip,
    _["group_covariance"]=fit.parameter_mean.group_covariance,_["residual_covariance"]=fit.parameter_mean.sampling_error_covariance,
    _["pattern_weights"]=fit.parameter_mean.pattern_weights,_["component_weights"]=fit.parameter_mean.component_weights,
    _["maximum_chain_pip_range"]=pip_range,_["patterns"]=double(prior.patterns.size()),
    _["preparation_seconds"]=std::chrono::duration<double>(ready-start).count(),
    _["fit_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-ready).count());
}
// [[Rcpp::export]]
Rcpp::List study_factor_fit(Rcpp::NumericMatrix C,Rcpp::NumericMatrix factor,
    Rcpp::NumericVector coordinates,Rcpp::NumericVector score,int seed=20261224) {
  using namespace Rcpp;const auto start=std::chrono::steady_clock::now();
  gbayes::FixedGaussianStatistics dense,factored;const auto p=static_cast<std::size_t>(C.nrow());
  if(p==0||C.ncol()!=C.nrow()||factor.ncol()!=C.nrow()||coordinates.size()!=factor.nrow()||score.size()!=C.nrow()||seed<0)
    stop("Factor study shapes or seed differ");
  const auto features=study_axis(rownames(C),p,"C row");
  if(study_axis(colnames(C),p,"C column")!=features)stop("C axis labels/order differ");
  if(!Rf_isNull(colnames(factor))&&study_axis(colnames(factor),p,"factor column")!=features)
    stop("Factor axis labels/order differ");
  if(!Rf_isNull(score.names())&&study_axis(score.names(),p,"score")!=features)stop("Score axis labels/order differ");
  dense.marker_ids=features;dense.trait="T1";
  dense.score=as<std::vector<double>>(score);dense.provenance="Exact dense study";dense.effect_units="standardized";
  dense.cross_products=gbayes::dense_cross_products(p,as<std::vector<double>>(C));const auto ready=std::chrono::steady_clock::now();
  factored=dense;factored.cross_products=std::make_shared<gbayes::FactorizedCrossProducts>(factor.nrow(),p,
    as<std::vector<double>>(factor),gbayes::Factorization::exact);factored.response_coordinates=as<std::vector<double>>(coordinates);
  const auto factor_ready=std::chrono::steady_clock::now();
  gbayes::BayesCPrior prior;prior.slab_variance=.02;prior.residual_variance=1;prior.inclusion_probability=.1;
  gbayes::BayesCControls control;control.sampling_sweeps=500;control.burnin=100;control.chain_seeds={static_cast<std::uint32_t>(seed)};
  const auto a=gbayes::fit_bayesc(dense,prior,control);const auto a_end=std::chrono::steady_clock::now();
  const auto b=gbayes::fit_bayesc(factored,prior,control);
  return List::create(_["dense_mean"]=a.mean,_["factor_mean"]=b.mean,_["dense_pip"]=a.pip,_["factor_pip"]=b.pip,
    _["dense_bind_seconds"]=std::chrono::duration<double>(ready-start).count(),
    _["factor_bind_seconds"]=std::chrono::duration<double>(factor_ready-ready).count(),
    _["dense_fit_seconds"]=std::chrono::duration<double>(a_end-factor_ready).count(),
    _["factor_fit_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-a_end).count());
}
