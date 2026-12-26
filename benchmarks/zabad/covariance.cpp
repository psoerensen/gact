// Small-block simulation diagnostic only. The synthetic N=M makes the
// bivariate LDSC slope estimate the per-marker signal covariance.
#include <gcorr/ldsc.hpp>
#include <gsolve/dense_spd_factorization.hpp>
#include <iostream>
#include <iomanip>
#include <cmath>

int main(int argc,char** argv){
  if(argc!=3) return 1;
  size_t k=std::stoul(argv[1]), m=k*std::stoul(argv[2]);
  if(!k || !m || k>4096 || m>100000) return 2;
  gcorr::BivariateInput in;
  in.trait1.trait_name="a";
  in.trait2.trait_name="b";
  in.trait1.sample_sizes=in.trait2.sample_sizes=gcorr::SampleSizes::scalar(m);
  in.heritability_marker_count=m;
  std::vector<double> L(k*k),z(2*m);
  for(size_t offset=0;offset<m;offset+=k){
    if(!std::cin.read(reinterpret_cast<char*>(L.data()),8*L.size()))return 3;
    gsolve::DenseSpdFactorization factor({L.data(),k,k,k});
    if(!factor.status().is_ok()) return 4;
    for(size_t i=0;i<k;++i){
      double s=0;
      for(size_t j=0;j<k;++j) s+=L[i*k+j]*L[i*k+j];
      in.regression_ld_scores.values.push_back(s);
      in.regression_ld_scores.marker_ids.push_back(std::to_string(offset+i));
    }
  }
  in.weight_ld_scores=in.regression_ld_scores;
  in.trait1.z_scores.marker_ids=in.trait2.z_scores.marker_ids=in.regression_ld_scores.marker_ids;
  if(!std::cin.read(reinterpret_cast<char*>(z.data()),8*z.size()))return 5;
  for(size_t i=0;i<m;++i){
    in.trait1.z_scores.values.push_back(z[2*i]);
    in.trait2.z_scores.values.push_back(z[2*i+1]);
  }
  auto fit=gcorr::fit_bivariate_ldsc(in);
  std::cout<<std::setprecision(16)<<fit.raw_genetic_covariance<<" "<<fit.raw_cross_trait_intercept<<"\n";
}
