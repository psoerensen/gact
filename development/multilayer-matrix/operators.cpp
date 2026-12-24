// Experimental annotation operators. No statistical estimator or storage ABI.
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <vector>
#include <gbayes/gaussian_ridge.hpp>
#ifdef GACT_STUDY_GSEA
#include <gsea/set_cross_products.hpp>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
enum class Layout { sparse, packed, runs, adaptive, dense };
void check(bool valid, const char* message) {
  if (!valid) throw std::invalid_argument(message);
}
struct Column {
  Layout layout;
  std::vector<std::uint32_t> indices;
  std::vector<std::uint64_t> bits;
  std::vector<std::pair<std::uint32_t, std::uint32_t>> runs;
  std::vector<double> values;
  bool weighted = false;
  std::size_t count = 0;
  std::uint64_t bytes() const {
    return indices.size()*4 + bits.size()*8 + runs.size()*8 + values.size()*8;
  }
  double at(std::uint32_t row) const {
    if (layout == Layout::dense) return values[row];
    if (layout == Layout::packed) return (bits[row/64] >> (row%64)) & 1;
    if (layout == Layout::runs) {
      auto end = std::upper_bound(runs.begin(), runs.end(), row,
        [](auto value, const auto& run) { return value < run.first; });
      return end != runs.begin() && row < std::prev(end)->second ? 1 : 0;
    }
    auto found = std::lower_bound(indices.begin(), indices.end(), row);
    if (found == indices.end() || *found != row) return 0;
    return weighted ? values[found-indices.begin()] : 1;
  }
  template<class Function> void visit(Function function) const {
    if (layout == Layout::dense) {
      for (std::size_t i=0; i<values.size(); ++i)
        if (values[i] != 0) function(i, values[i]);
    } else if (layout == Layout::packed) {
      for (std::size_t word=0; word<bits.size(); ++word) {
        auto active=bits[word];
        while (active) {
          const auto bit=__builtin_ctzll(active);
          function(word*64+bit, 1.);
          active &= active-1;
        }
      }
    } else if (layout == Layout::runs) {
      for (const auto& run:runs)
        for (auto i=run.first; i<run.second; ++i) function(i, 1.);
    } else {
      for (std::size_t k=0; k<indices.size(); ++k)
        function(indices[k], weighted ? values[k] : 1.);
    }
  }
};
struct Design {
  std::size_t rows;
  std::vector<Column> columns;
};
Design& design(SEXP pointer) {
  check(TYPEOF(pointer)==EXTPTRSXP && R_ExternalPtrTag(pointer)==Rf_install("gact-study-design"),
        "Expected an experimental annotation design");
  auto* value=static_cast<Design*>(R_ExternalPtrAddr(pointer));
  check(value, "Closed annotation design");
  return *value;
}
void finalize(SEXP pointer) {
  delete static_cast<Design*>(R_ExternalPtrAddr(pointer));
  R_ClearExternalPtr(pointer);
}
int threads(SEXP value) {
  const int count=Rf_asInteger(value);
  check(count>=1 && count<=32, "threads must be between 1 and 32");
  return count;
}
void matrix(SEXP value, std::size_t rows) {
  check(TYPEOF(value)==REALSXP && Rf_isMatrix(value), "Expected an FP64 matrix");
  check(static_cast<std::size_t>(Rf_nrows(value))==rows, "Matrix row mismatch");
  for (R_xlen_t i=0; i<XLENGTH(value); ++i)
    check(std::isfinite(REAL(value)[i]), "Nonfinite numerical input; supply a common observed-row mask");
}
}

#define STUDY_CATCH catch(const std::exception& error) { Rf_error("%s",error.what()); } return R_NilValue;

extern "C" SEXP study_create(SEXP members, SEXP weights, SEXP rows, SEXP requested) {
  try {
    auto result=std::make_unique<Design>();
    const int nr=Rf_asInteger(rows), mode=Rf_asInteger(requested);
    check(nr>0 && mode>=0 && mode<=4 && TYPEOF(members)==VECSXP, "Invalid dimensions/layout");
    const bool weighted=weights!=R_NilValue;
    check(!weighted || (TYPEOF(weights)==VECSXP && XLENGTH(weights)==XLENGTH(members)),
          "Weight column mismatch");
    check(!weighted || mode==0 || mode==4, "Weighted data require sparse or dense layout");
    result->rows=nr;
    for (R_xlen_t j=0; j<XLENGTH(members); ++j) {
      SEXP indices=VECTOR_ELT(members,j);
      check(TYPEOF(indices)==INTSXP, "Membership rows must be zero-based integers");
      Column column; column.layout=static_cast<Layout>(mode); column.weighted=weighted;
      std::vector<std::uint32_t> selected;
      for (R_xlen_t k=0; k<XLENGTH(indices); ++k) {
        const auto row=INTEGER(indices)[k];
        check(row>=0 && row<nr && (selected.empty() || selected.back()<static_cast<unsigned>(row)),
              "Membership rows must be unique, sorted and in range");
        selected.push_back(row);
      }
      column.count=selected.size();
      std::vector<std::pair<std::uint32_t,std::uint32_t>> runs;
      for (auto row:selected) {
        if (!runs.empty() && runs.back().second==row) ++runs.back().second;
        else runs.emplace_back(row,row+1);
      }
      if (mode==3) {
        column.layout=Layout::sparse;
        if (runs.size()*8 < selected.size()*4) column.layout=Layout::runs;
        if (((std::size_t(nr)+63)/64)*8 < std::min(selected.size()*4,runs.size()*8))
          column.layout=Layout::packed;
      }
      if (column.layout==Layout::dense) column.values.assign(nr,0);
      if (column.layout==Layout::packed) column.bits.assign((nr+63)/64,0);
      if (weighted) {
        auto values=VECTOR_ELT(weights,j);
        check(TYPEOF(values)==REALSXP && XLENGTH(values)==XLENGTH(indices), "Invalid weight extent");
        for (R_xlen_t k=0; k<XLENGTH(values); ++k) {
          const auto value=REAL(values)[k];
          check(std::isfinite(value), "Nonfinite annotation weight");
          if (column.layout==Layout::dense) column.values[selected[k]]=value;
          else column.values.push_back(value);
        }
      }
      if (column.layout==Layout::sparse) column.indices=std::move(selected);
      if (column.layout==Layout::runs) column.runs=std::move(runs);
      if (column.layout==Layout::packed)
        for (auto row:selected) column.bits[row/64] |= std::uint64_t{1}<<(row%64);
      if (column.layout==Layout::dense && !weighted)
        for (auto row:selected) column.values[row]=1;
      result->columns.push_back(std::move(column));
    }
    SEXP pointer=PROTECT(R_MakeExternalPtr(result.release(),Rf_install("gact-study-design"),R_NilValue));
    R_RegisterCFinalizerEx(pointer,finalize,static_cast<Rboolean>(1));
    UNPROTECT(1);
    return pointer;
  } STUDY_CATCH
}

extern "C" SEXP study_product(SEXP pointer, SEXP values, SEXP transposed, SEXP workers) {
  try {
    const auto& x=design(pointer);
    const bool transpose=Rf_asLogical(transposed)==TRUE;
    const auto n=x.rows,p=x.columns.size();
    matrix(values,transpose?n:p);
    const auto traits=Rf_ncols(values);
    const int team=threads(workers);
    SEXP result=PROTECT(Rf_allocMatrix(REALSXP,transpose?p:n,traits));
    double* out=REAL(result); const double* input=REAL(values);
    std::fill(out,out+XLENGTH(result),0.);
    if (transpose) {
      // Prefix sums are needed only for a run representation.
      const bool prefix=std::any_of(x.columns.begin(),x.columns.end(),
        [](const auto& column){return column.layout==Layout::runs;});
      std::vector<double> sums;
      if (prefix) {
        sums.assign((n+1)*traits,0.);
        for (int t=0;t<traits;++t)
          for(std::size_t i=0;i<n;++i) sums[(n+1)*t+i+1]=sums[(n+1)*t+i]+input[n*t+i];
      }
      #pragma omp parallel for num_threads(team) schedule(static)
      for (std::size_t j=0;j<p;++j) {
        const auto& column=x.columns[j];
        for (int t=0;t<traits;++t) {
          double sum=0;
          if(column.layout==Layout::runs)
            for(const auto& run:column.runs) sum+=sums[(n+1)*t+run.second]-sums[(n+1)*t+run.first];
          else column.visit([&](auto row,double weight){sum+=weight*input[n*t+row];});
          out[p*t+j]=sum;
        }
      }
    } else {
      #pragma omp parallel for num_threads(team) schedule(static)
      for(int t=0;t<traits;++t)
        for(std::size_t j=0;j<p;++j) {
          const auto coefficient=input[p*t+j];
          x.columns[j].visit([&](auto row,double weight){out[n*t+row]+=weight*coefficient;});
        }
    }
    UNPROTECT(1);return result;
  } STUDY_CATCH
}

extern "C" SEXP study_cross(SEXP left, SEXP right, SEXP workers) {
  try {
    const auto& x=design(left); const auto& y=design(right);
    check(x.rows==y.rows,"Cross-layer row mismatch");
    const auto p=x.columns.size(),q=y.columns.size();
    check(double(p)*q<=16*1024*1024,"Cross-product exceeds experimental 128 MiB output budget");
    const int team=threads(workers);
    SEXP result=PROTECT(Rf_allocMatrix(REALSXP,p,q));auto* out=REAL(result);
    #pragma omp parallel for num_threads(team) schedule(static)
    for(std::size_t j=0;j<q;++j) {
      for(std::size_t i=0;i<p;++i) {
        const auto& a=x.columns[i];const auto& b=y.columns[j];double sum=0;
        if(a.layout==Layout::packed && b.layout==Layout::packed) {
          for(std::size_t k=0;k<a.bits.size();++k) sum+=__builtin_popcountll(a.bits[k]&b.bits[k]);
        } else if(a.count<b.count)
          a.visit([&](auto row,double value){sum+=value*b.at(row);});
        else b.visit([&](auto row,double value){sum+=value*a.at(row);});
        out[i+p*j]=sum;
      }
    }
    UNPROTECT(1);return result;
  } STUDY_CATCH
}

extern "C" SEXP study_extract(SEXP pointer, SEXP rows, SEXP columns) {
  try {
    const auto& x=design(pointer);
    check(TYPEOF(rows)==INTSXP && TYPEOF(columns)==INTSXP,"Expected integer selection");
    for(R_xlen_t i=0;i<XLENGTH(rows);++i)
      check(INTEGER(rows)[i]>=0 && static_cast<unsigned>(INTEGER(rows)[i])<x.rows,"Invalid selected row");
    for(R_xlen_t i=0;i<XLENGTH(columns);++i)
      check(INTEGER(columns)[i]>=0 && static_cast<unsigned>(INTEGER(columns)[i])<x.columns.size(),
            "Invalid selected column");
    SEXP result=PROTECT(Rf_allocMatrix(REALSXP,XLENGTH(rows),XLENGTH(columns)));
    for(R_xlen_t j=0;j<XLENGTH(columns);++j)
      for(R_xlen_t i=0;i<XLENGTH(rows);++i)
        REAL(result)[i+j*XLENGTH(rows)]=x.columns[INTEGER(columns)[j]].at(INTEGER(rows)[i]);
    UNPROTECT(1);return result;
  } STUDY_CATCH
}

extern "C" SEXP study_info(SEXP pointer) {
  try {
    const auto& x=design(pointer);
    SEXP result=PROTECT(Rf_allocMatrix(REALSXP,x.columns.size(),6));
    for(std::size_t i=0;i<x.columns.size();++i) {
      REAL(result)[i]=static_cast<int>(x.columns[i].layout);
      REAL(result)[i+x.columns.size()]=x.columns[i].bytes();
      REAL(result)[i+2*x.columns.size()]=x.columns[i].count;
      REAL(result)[i+3*x.columns.size()]=sizeof(Column);
      double sum=0,squares=0;
      x.columns[i].visit([&](auto,double value){sum+=value;squares+=value*value;});
      REAL(result)[i+4*x.columns.size()]=sum;
      REAL(result)[i+5*x.columns.size()]=squares;
    }
    UNPROTECT(1);return result;
  } STUDY_CATCH
}

extern "C" SEXP study_memory() {
  double peak=NA_REAL;
  #ifdef _WIN32
  PROCESS_MEMORY_COUNTERS counters{};
  if(GetProcessMemoryInfo(GetCurrentProcess(),&counters,sizeof(counters)))
    peak=double(counters.PeakWorkingSetSize);
  #else
  struct rusage usage{};
  if(getrusage(RUSAGE_SELF,&usage)==0) peak=double(usage.ru_maxrss)*1024;
  #endif
  return Rf_ScalarReal(peak);
}

namespace {
// Adapter only: the installed gbayes/gsolve implementation owns ridge/PCG.
class AnnotationCrossProducts final : public gbayes::CrossProducts {
  const Design& x_;
  std::vector<double> centers_, scales_, diagonal_;
 public:
  AnnotationCrossProducts(const Design& x,const double* centers,const double* scales)
      : x_(x),centers_(centers,centers+x.columns.size()),
        scales_(scales,scales+x.columns.size()),diagonal_(x.columns.size()) {
    for(std::size_t j=0;j<size();++j) {
      check(std::isfinite(centers_[j]) && std::isfinite(scales_[j]) && scales_[j]>0,
            "Invalid ridge transform");
      double sum=0,squares=0;
      x_.columns[j].visit([&](auto,double v){sum+=v;squares+=v*v;});
      diagonal_[j]=(squares-2*centers_[j]*sum+x.rows*centers_[j]*centers_[j])/
                    (scales_[j]*scales_[j]);
    }
  }
  std::size_t size() const noexcept override {return x_.columns.size();}
  double diagonal(std::size_t j) const override {return diagonal_.at(j);}
  std::vector<double> multiply(const std::vector<double>& coefficients) const override {
    check(coefficients.size()==size(),"Ridge coefficient extent mismatch");
    double offset=0;
    for(std::size_t j=0;j<size();++j)offset+=centers_[j]*coefficients[j]/scales_[j];
    std::vector<double> fitted(x_.rows,-offset),result(size());
    for(std::size_t j=0;j<size();++j)
      x_.columns[j].visit([&](auto row,double v){fitted[row]+=v*coefficients[j]/scales_[j];});
    double total=0;for(auto v:fitted)total+=v;
    for(std::size_t j=0;j<size();++j) {
      double value=-centers_[j]*total;
      x_.columns[j].visit([&](auto row,double v){value+=v*fitted[row];});
      result[j]=value/scales_[j];
    }
    return result;
  }
  void add_column(std::size_t j,double multiplier,std::vector<double>& target) const override {
    std::vector<double> basis(size());basis.at(j)=multiplier;
    const auto column=multiply(basis);
    check(target.size()==size(),"Ridge target extent mismatch");
    for(std::size_t i=0;i<size();++i)target[i]+=column[i];
  }
};
}

extern "C" SEXP study_ridge(SEXP pointer,SEXP score,SEXP centers,SEXP scales,SEXP penalty) {
  try {
    const auto& x=design(pointer);matrix(score,x.columns.size());
    check(TYPEOF(centers)==REALSXP && TYPEOF(scales)==REALSXP &&
          XLENGTH(centers)==static_cast<R_xlen_t>(x.columns.size()) &&
          XLENGTH(scales)==XLENGTH(centers),"Invalid ridge transform extent");
    auto products=std::make_shared<AnnotationCrossProducts>(x,REAL(centers),REAL(scales));
    const double lambda=Rf_asReal(penalty);
    check(std::isfinite(lambda) && lambda>0,"Ridge penalty must be positive");
    SEXP result=PROTECT(Rf_allocMatrix(REALSXP,x.columns.size(),Rf_ncols(score)));
    gsolve::PcgOptions control;control.relative_tolerance=1e-11;control.maximum_iterations=2000;
    for(int t=0;t<Rf_ncols(score);++t) {
      gbayes::FixedGaussianStatistics data;data.cross_products=products;
      data.score.assign(REAL(score)+t*x.columns.size(),REAL(score)+(t+1)*x.columns.size());
      for(std::size_t j=0;j<x.columns.size();++j)data.marker_ids.push_back("feature"+std::to_string(j));
      data.trait="trait"+std::to_string(t);data.effect_units="supplied transformed annotations";
      data.provenance="experimental gact annotation adapter";
      const auto fit=gbayes::fit_gaussian_ridge(data,{},lambda,control);
      std::copy(fit.effects.begin(),fit.effects.end(),REAL(result)+t*x.columns.size());
    }
    UNPROTECT(1);return result;
  } STUDY_CATCH
}

#ifdef GACT_STUDY_GSEA
extern "C" SEXP study_owner_statistics(SEXP pointer,SEXP response) {
  try {
    const auto& x=design(pointer);matrix(response,x.rows);
    check(Rf_ncols(response)==1,"Owner reference takes one trait at a time");
    gsea::Universe universe;universe.provenance="experimental gact annotation comparison";
    for(std::size_t i=0;i<x.rows;++i)universe.ids.push_back("row"+std::to_string(i));
    std::vector<gsea::SetDefinition> sets;
    for(std::size_t j=0;j<x.columns.size();++j) {
      check(!x.columns[j].weighted,"Owner binary-set reference requires unit membership");
      gsea::SetDefinition set;set.name="feature"+std::to_string(j);
      x.columns[j].visit([&](auto row,double){set.members.push_back(universe.ids[row]);});
      sets.push_back(std::move(set));
    }
    gsea::PreparedSets prepared(universe,sets);
    gsea::NamedValues values{universe.ids,std::vector<double>(REAL(response),REAL(response)+x.rows)};
    const auto result=gsea::set_cross_products(prepared,values,true,true,false);
    SEXP out=PROTECT(Rf_allocVector(VECSXP,2));
    SEXP gram=PROTECT(Rf_allocMatrix(REALSXP,x.columns.size(),x.columns.size()));
    SEXP score=PROTECT(Rf_allocVector(REALSXP,x.columns.size()));
    std::copy(result.xx.begin(),result.xx.end(),REAL(gram));
    std::copy(result.xy.begin(),result.xy.end(),REAL(score));
    SET_VECTOR_ELT(out,0,gram);SET_VECTOR_ELT(out,1,score);
    UNPROTECT(3);return out;
  } STUDY_CATCH
}
#endif
