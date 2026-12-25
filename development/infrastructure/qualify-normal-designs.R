args<-commandArgs(TRUE)
if(length(args)!=2)stop("Usage: qualify-normal-designs.R ANNOTATIONS NEW_CSV")
library(gact);library(Matrix)
root<-normalizePath(args[1],mustWork=TRUE);output<-args[2];if(file.exists(output))stop("Retained output exists")
files<-c("go.rds","reactome2ensg.rds","string2ensg.rds","stitch2ensg.rds","drug2ensg.rds")
raw<-lapply(file.path(root,files),readRDS);sets<-lapply(raw,function(x)lapply(x,function(y)unique(as.character(y[!is.na(y)&nzchar(y)]))))
coordinates<-readRDS(file.path(root,"GRCh38_genesplus_annotation.rds"));ids<-as.character(coordinates$EnsemblID)
ids<-unique(c(ids[!is.na(ids)&nzchar(ids)],sort(unique(unlist(sets,use.names=FALSE)))))
stopifnot(length(ids)==85361);set.seed(20261224);Y<-matrix(rnorm(length(ids)*4),length(ids),4,dimnames=list(ids,paste0("simulated",1:4)))
ga<-list(dirs=c(gsets=root));results<-data.frame()
for(feature in c("GO","Pathways","ProteinComplexes","ChemicalComplexes")) {
  start<-Sys.time();op<-designMatrixDB(ga,feature=feature,rowFeatureID=ids,format="operator",representation="unit",memory_mb=1024)
  elapsed<-as.numeric(difftime(Sys.time(),start,units="secs"));reference<-designMatrixDB(ga,feature=feature,rowFeatureID=ids,format="sparse")
  value<-gbase::matrix_product(op,Y);error<-max(abs(value-as.matrix(crossprod(reference,Y))));stopifnot(error<1e-8,gbase::matrix_operator_info(op)$products==1,op$storage=="unit")
  results<-rbind(results,data.frame(feature,rows=nrow(reference),columns=ncol(reference),memberships=length(reference@x),
    backend="gsolve::UnitRectangularOperator",normal_entry="gact::designMatrixDB(format=operator)",load_and_construction_seconds=elapsed,max_abs_error=error))
  write.csv(results,output,row.names=FALSE)
}
