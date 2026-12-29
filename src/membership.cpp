#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <cstdint>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <map>
#include <algorithm>

namespace {
void check(bool ok){if(!ok)throw std::runtime_error("Invalid annotation slot, range or I/O");}
std::string prefix(SEXP p){
 const std::uint16_t one=1;
 check(*reinterpret_cast<const unsigned char*>(&one)&&sizeof(double)==8);
 return std::string(CHAR(STRING_ELT(p,0)))+"/";
}
template<class T> void put(std::ofstream& out,const T* data,std::size_t n){
 if(n)out.write(reinterpret_cast<const char*>(data),sizeof(T)*n);
 check(bool(out));
}
template<class T> T get(std::ifstream& in,std::uint64_t at){
 check(at<=INT64_MAX/sizeof(T));
 T v;
 in.seekg(static_cast<std::streamoff>(at*sizeof(T)));
 check(bool(in.read(reinterpret_cast<char*>(&v),sizeof(T))));
 return v;
}
}

// The Matrix input has int32 slots. Widen offsets before seeking or multiplying.
extern "C" SEXP membership_write(SEXP dir,SEXP nr,SEXP p,SEXP i,SEXP x,SEXP pack){
 try{
  auto path=prefix(dir);
  const auto n=Rf_asInteger(nr);
  check(n>0&&TYPEOF(p)==INTSXP&&TYPEOF(i)==INTSXP&&XLENGTH(p)>1&&
        INTEGER(p)[0]==0&&INTEGER(p)[XLENGTH(p)-1]==XLENGTH(i));
  const bool bits=Rf_asLogical(pack);
  check(x==R_NilValue||(!bits&&TYPEOF(x)==REALSXP&&XLENGTH(x)==XLENGTH(i)));
  std::ofstream out(path+(bits?"words":"p64"),std::ios::binary);
  const auto width=(std::uint64_t(n)+63)/64;
  std::vector<std::uint64_t> words(bits?width:0);
  std::uint64_t off=0;
  if(!bits)put(out,&off,1);
  for(R_xlen_t col=1;col<XLENGTH(p);++col){
   auto end=INTEGER(p)[col];
   check(end>=0&&std::uint64_t(end)>=off&&end<=XLENGTH(i));
   int last=-1;
   std::fill(words.begin(),words.end(),0);
   for(;off<std::uint64_t(end);++off){
    int row=INTEGER(i)[off];
    check(row>last&&row<n);
    if(bits)words[row/64]|=std::uint64_t(1)<<(row%64);
    if(x!=R_NilValue)check(std::isfinite(REAL(x)[off])&&REAL(x)[off]!=0);
    last=row;
   }
   if(bits)put(out,words.data(),width);else put(out,&off,1);
  }
  out.close();check(bool(out));
  if(!bits){
   std::ofstream rows(path+"i",std::ios::binary);
   put(rows,INTEGER(i),XLENGTH(i));rows.close();check(bool(rows));
   if(x!=R_NilValue){
    std::ofstream values(path+"x",std::ios::binary);
    put(values,REAL(x),XLENGTH(x));values.close();check(bool(values));
   }
  }
 }catch(const std::exception& e){Rf_error("%s",e.what());}
 return R_NilValue;
}

// Interactive access returns selected triplets only. Physical axes are zero-based.
extern "C" SEXP membership_read(SEXP dir,SEXP nr,SEXP rows,SEXP cols,SEXP kind,SEXP limit){
 try{
  auto path=prefix(dir);
  const auto n=Rf_asInteger(nr);
  check(n>0&&TYPEOF(rows)==INTSXP&&TYPEOF(cols)==INTSXP);
  const int type=Rf_asInteger(kind);
  std::ifstream p(path+(type==2?"words":"p64"),std::ios::binary),ii,xx;
  if(type!=2)ii.open(path+"i",std::ios::binary);
  if(type==1)xx.open(path+"x",std::ios::binary);
  std::map<int,int> index;
  for(int j=0;j<XLENGTH(rows);++j){
   int r=INTEGER(rows)[j];
   check(r>=0&&r<n&&index.emplace(r,j+1).second);
  }
  std::vector<int> a,b;
  std::vector<double> x;
  const double max=Rf_asReal(limit);
  for(int j=0;j<XLENGTH(cols);++j){
   const auto col=INTEGER(cols)[j];check(col>=0);
   auto append=[&](int row,double value){
    check(x.size()<max&&std::isfinite(value));
    a.push_back(row);b.push_back(j+1);x.push_back(value);
   };
   if(type==2){
    std::uint64_t word=0,prev=UINT64_MAX;
    for(auto& row:index){
     auto pos=((std::uint64_t(n)+63)/64)*col+row.first/64;
     if(pos!=prev){word=get<std::uint64_t>(p,pos);prev=pos;}
     if((word>>(row.first%64))&1)append(row.second,1);
    }
   }else{
    auto start=get<std::uint64_t>(p,col),end=get<std::uint64_t>(p,std::uint64_t(col)+1);
    check(end>=start&&end-start<=std::uint64_t(n)&&end<=INT64_MAX/8);
    ii.seekg(start*4);if(type==1)xx.seekg(start*8);
    int last=-1;
    for(auto at=start;at<end;++at){
     int r;double value=1;
     check(bool(ii.read(reinterpret_cast<char*>(&r),4))&&r>last&&r<n);last=r;
     if(type==1)check(bool(xx.read(reinterpret_cast<char*>(&value),8)));
     auto f=index.find(r);if(f!=index.end())append(f->second,value);
    }
   }
  }
  SEXP ans=PROTECT(Rf_allocVector(VECSXP,3));
  SET_VECTOR_ELT(ans,0,Rf_allocVector(INTSXP,a.size()));
  SET_VECTOR_ELT(ans,1,Rf_allocVector(INTSXP,b.size()));
  SET_VECTOR_ELT(ans,2,Rf_allocVector(REALSXP,x.size()));
  std::copy(a.begin(),a.end(),INTEGER(VECTOR_ELT(ans,0)));
  std::copy(b.begin(),b.end(),INTEGER(VECTOR_ELT(ans,1)));
  std::copy(x.begin(),x.end(),REAL(VECTOR_ELT(ans,2)));
  UNPROTECT(1);return ans;
 }catch(const std::exception& e){Rf_error("%s",e.what());}
 return R_NilValue;
}

// Bind verified metadata by object identity under R copy-on-modify. A serialized
// pointer has no live address and must be reopened in the receiving process.
extern "C" SEXP membership_session(SEXP handle,SEXP meta,SEXP seal){
 static int token;
 if(handle==R_NilValue)return R_MakeExternalPtr(&token,seal,meta);
 return Rf_ScalarLogical(TYPEOF(handle)==EXTPTRSXP&&R_ExternalPtrAddr(handle)==&token&&
                         R_ExternalPtrProtected(handle)==meta&&R_ExternalPtrTag(handle)==seal);
}
