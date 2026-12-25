args<-commandArgs(TRUE)
stopifnot(length(args)==3L)
source_root<-normalizePath(args[1],winslash='/');destination<-args[2];gact_root<-normalizePath(args[3],winslash='/')
if(file.exists(destination))stop('Refusing to overwrite retained fixture')
# Source the maintained workflows without installing their whole acquisition
# package. These two normal entry points perform reads only for these choices.
source(file.path(gact_root,'R/use_gact.R'))
GA<-list(dirs=c(gsea=source_root,gsets=source_root))
stat<-getVEGAS(GAlist=GA,studyID=c('GWAS1','GWAS2'))
sets<-getFeatureSets(GAlist=GA,feature='Pathways',minsets=50)
ann<-readRDS(file.path(source_root,'genesplus_annotation.rds'))
idcol<-intersect(c('EnsemblID','gene_id'),names(ann))[1]
chromosome<-ann$chr[match(rownames(stat),ann[[idcol]])]
stopifnot(nrow(stat)==17955L,ncol(stat)==2L,length(sets)==1324L,
 all(is.finite(stat)),!anyNA(chromosome),length(unique(chromosome))==22L)
dir.create(dirname(destination),recursive=TRUE,showWarnings=FALSE)
saveRDS(list(stat=stat,sets=sets,chromosome=chromosome,annotation_id=idcol),destination)
cat('Reconstructed through maintained getVEGAS/getFeatureSets; verify file hash separately.\n')
