// Input: one signed upper triangle followed by n x k row-major doubles.
#include "packed_ld.hpp"
#include <gmat/sparse_ld_csr.hpp>
#include <chrono>
#include <iostream>
#include <iomanip>
#include <cmath>

using namespace std;
int main(int argc, char** argv) {
  if(argc!=3) return 1;
  size_t n=stoul(argv[1]), k=stoul(argv[2]);
  if(!n || n>4096 || !k || k>100) return 2;
  vector<int8_t> q(n*(n-1)/2);
  vector<double> x(n*k);
  cin.read(reinterpret_cast<char*>(q.data()),q.size());
  cin.read(reinterpret_cast<char*>(x.data()),8*x.size());
  if(!cin) return 3;
  vector<uint64_t> ptr{0};
  vector<uint32_t> col;
  vector<float> val;
  size_t p=0;
  for(size_t i=0;i<n;++i){
    for(size_t j=i+1;j<n;++j,++p) if(q[p]){
      col.push_back(j);
      val.push_back(q[p]/127.f);
    }
    ptr.push_back(val.size());
  }
  size_t bytes=8*ptr.size()+8*val.size();
  gmat::SparseLdCsr csr(n,move(ptr),move(col),move(val));
  gmat::PackedLdBlock a(n,move(q));
  auto start=chrono::steady_clock::now();
  vector<double> y;
  for(int r=0;r<5;++r) y=a.multiply(x,k);
  auto mid=chrono::steady_clock::now();
  vector<double> z(n*k), v(n);
  for(int r=0;r<5;++r) for(size_t t=0;t<k;++t){
    for(size_t i=0;i<n;++i) v[i]=x[i*k+t];
    auto b=csr.matvec(v);
    for(size_t i=0;i<n;++i) z[i*k+t]=b[i];
  }
  auto end=chrono::steady_clock::now();
  auto score=a.cross_scores(a);
  vector<double> update(n,0);
  a.add_column(n/2,-.25,update);
  for(auto s:{&y,&z,&score,&update})
    cout.write(reinterpret_cast<char*>(s->data()),s->size()*8);
  cerr<<setprecision(10)<<chrono::duration<double>(mid-start).count()/5<<" "
      <<chrono::duration<double>(end-mid).count()/5<<" "<<bytes<<"\n";
}
