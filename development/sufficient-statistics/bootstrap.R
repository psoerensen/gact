args <- commandArgs(TRUE)
stopifnot(length(args)>=4)
suite <- normalizePath(args[1],winslash='/');owner <- normalizePath(args[2],winslash='/')
prefix <- normalizePath(args[3],winslash='/');cache <- normalizePath(args[4],winslash='/',mustWork=FALSE)
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
Sys.setenv(PKG_CPPFLAGS=paste0('-I"',owner,'/include" -I"',prefix,'/include"'),
  PKG_LIBS=paste0('-L"',owner,'/lib" -L"',prefix,'/lib" -lgsea_bayes -lgsea -lgbayes -lgmat -lgbits -lgsolve'),
  PKG_CXXFLAGS='-std=gnu++17')
for(file in c('pathways.cpp','set_cross_products.cpp'))
  Rcpp::sourceCpp(file.path(suite,'packages/gsea/src',file),cacheDir=cache,rebuild=FALSE)
for(file in list.files(file.path(suite,'packages/gsea/R'),full.names=TRUE))
  if(!basename(file)%in%c('RcppExports.R','gsea.R','blr.R'))source(file)
if(length(args)>4)source(args[5])
