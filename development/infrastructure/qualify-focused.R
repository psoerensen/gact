# Installed-package checks only. Native builds and databases are not modified.
args<-commandArgs(TRUE)
if(length(args)!=1)stop('Usage: qualify-focused.R REPOSITORIES_ROOT')
root<-normalizePath(args[1],mustWork=TRUE)
library(gact);library(gbase);library(gbayes)
cases<-list(
  gact=c('direct-statistics','factor-statistics','fit-statistics','partition-statistics','prepared-statistics','indexed-marker-matrix'),
  gbase=c('indexed-matrix','matrix-operators'),
  gbayes=c('sparse-cross-products','factor-cross-products','source-checkpoint-scope'))
for(package in names(cases)) {
  tests<-if(package=='gact')file.path(root,'gact/tests/testthat') else file.path(root,'gsuite/packages',package,'tests/testthat')
  for(case in cases[[package]])testthat::test_file(file.path(tests,paste0('test-',case,'.R')),package=package,reporter='summary',stop_on_failure=TRUE)
}
