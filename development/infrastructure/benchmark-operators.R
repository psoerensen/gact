args<-commandArgs(TRUE)
if(length(args)!=5)stop("Usage: benchmark-operators.R ANNOTATIONS M1_DLL M1_R NEW_OUTPUT MAX_NATIVE_PACKED_COLUMNS (0=full)")
library(gact);library(Matrix)
annotation_root<-normalizePath(args[1],mustWork=TRUE);out<-args[4];if(dir.exists(out))stop("Retained output exists")
dir.create(out,recursive=TRUE);maximum<-as.integer(args[5])
dyn.load(normalizePath(args[2],mustWork=TRUE));source(args[3])
files<-c(GO="go.rds",Reactome="reactome2ensg.rds",STRING="string2ensg.rds",STITCH="stitch2ensg.rds",DrugTargets="drug2ensg.rds")
raw<-lapply(file.path(annotation_root,files),readRDS);names(raw)<-names(files)
sets<-lapply(raw,function(x)lapply(x,function(y)unique(as.character(y[!is.na(y)&nzchar(y)]))))
coordinates<-readRDS(file.path(annotation_root,"GRCh38_genesplus_annotation.rds"))
ids<-as.character(coordinates$EnsemblID);ids<-unique(c(ids[!is.na(ids)&nzchar(ids)],sort(unique(unlist(sets,use.names=FALSE)))))
stopifnot(length(ids)==85361)
set.seed(20261224);Y<-matrix(rnorm(length(ids)*4),length(ids),4,dimnames=list(ids,paste0("simulated",1:4)))
times<-checks<-characteristics<-data.frame()
timed<-function(expr){start<-Sys.time();value<-force(expr);list(value=value,seconds=as.numeric(difftime(Sys.time(),start,units="secs")))}
record<-function(collection,route,operation,run,bytes=NA_real_) {
  times<<-rbind(times,data.frame(collection,route,operation,seconds=run$seconds,payload_bytes=bytes));write.csv(times,file.path(out,"timings.csv"),row.names=FALSE);run$value
}
near<-function(a,b,collection,route,operation){error<-max(abs(a-b));stopifnot(is.finite(error),error<1e-8*max(1,max(abs(b))));checks<<-rbind(checks,data.frame(collection,route,operation,max_abs_error=error));write.csv(checks,file.path(out,"checks.csv"),row.names=FALSE)}
for(name in names(sets)) {
  full<-sets[[name]];mapped<-lapply(full,function(s)sort(match(s,ids)))
  x<-record(name,"Matrix CSC","construction",timed(sparseMatrix(i=unlist(mapped,use.names=FALSE),j=rep(seq_along(mapped),lengths(mapped)),x=1,
    dims=c(length(ids),length(full)),dimnames=list(ids,names(full)))))
  ref<-record(name,"Matrix CSC","full X'Y",timed(as.matrix(crossprod(x,Y))),as.double(object.size(x)))
  characteristics<-rbind(characteristics,data.frame(collection=name,rows=length(ids),columns=length(full),memberships=sum(lengths(full)),
    raw_memberships=sum(lengths(raw[[name]])),density=sum(lengths(full))/(length(ids)*length(full))))
  for(storage in c("csc","unit","packed")) {
    selected<-if(storage=="packed"&&maximum>0)seq_len(min(maximum,ncol(x))) else seq_len(ncol(x));xs<-x[,selected,drop=FALSE]
    op<-record(name,paste("native",storage),"construction",timed(gbase::matrix_operator(xs,storage,maximum_bytes=1024^3,threads=1)))
    info<-gbase::matrix_operator_info(op)
    value<-record(name,paste("native",storage),paste0("X'Y (",length(selected)," columns)"),timed(gbase::matrix_product(op,Y)),info$resident_bytes)
    near(value,ref[selected,,drop=FALSE],name,storage,"X'Y")
    repeat_run<-timed(for(i in 1:3)value<-gbase::matrix_product(op,Y));repeat_run$seconds<-repeat_run$seconds/3
    record(name,paste("native",storage),"repeated X'Y average of 3",repeat_run,info$resident_bytes)
    chosen<-seq_len(min(128,length(selected)));columns<-gbase::matrix_columns(op,op$columns[chosen])
    near(columns,as.matrix(xs[,chosen,drop=FALSE]),name,storage,"extraction")
    # Bounded Gram block, not a claim that the full p*p matrix is affordable.
    small<-gbase::matrix_operator(xs[,chosen,drop=FALSE],storage,maximum_bytes=1024^3,threads=1)
    cross<-record(name,paste("native",storage),"128-column Gram",timed(gbase::matrix_crossprod(small,tile_columns=16)))
    near(cross,as.matrix(crossprod(xs[,chosen,drop=FALSE])),name,storage,"Gram")
    rm(op,small,columns,xs);gc()
  }
  old<-record(name,"M1 adaptive","construction",timed(annotation_operator(full,ids,"adaptive",assembly="GRCh38-gene-identities",provenance="retained M1 unique memberships")))
  result<-record(name,"M1 adaptive","full X'Y",timed(op_product(old,Y,threads=1)))
  near(result,ref,name,"M1 adaptive","X'Y")
  write.csv(characteristics,file.path(out,"dimensions.csv"),row.names=FALSE)
  cat("Qualified products:",name,ncol(x),"features\n");flush.console();rm(x,old,result,ref);gc()
}
sha<-function(path){con<-file(path,"rb");on.exit(close(con));as.character(openssl::sha256(con))}
write.csv(data.frame(file=basename(c(file.path(annotation_root,files),args[2],args[3])),sha256=vapply(c(file.path(annotation_root,files),args[2],args[3]),sha,character(1))),file.path(out,"inputs.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
