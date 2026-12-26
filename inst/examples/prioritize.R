# A small synthetic, already harmonised study. Replace raw with read.delim(path).
library(gact)
raw <- data.frame(id=paste0("v",1:24),chrom=rep(1:2,each=12),bp=101:124,
                  alt="A",ref="C",beta=sin(1:24)/5,se=.1)
raw$pval <- 2*pnorm(-abs(raw$beta/raw$se))
g <- normalizeStatSchema(raw,c(marker="id",chr="chrom",pos="bp",ea="alt",
                              nea="ref",b="beta",seb="se",p="pval"))
# In real analyses use an independent same-build LD manifest in matrix order.
manifest <- paste(raw$chrom,raw$bp,raw$alt,raw$ref,sep="_")
ids <- with(g,paste(chr,pos,ea,nea,sep="_"))
stopifnot(identical(ids,manifest),!anyDuplicated(ids),all(g$seb>0))
block <- function(i){
  C <- .25^abs(outer(i,i,"-"))
  dimnames(C) <- list(manifest[i],manifest[i])
  list(scores=matrix(g$b[i]/g$seb[i],ncol=1,dimnames=list(ids[i],"trait")),ld=C)
}
train <- block(1:12)
sets <- list(gene=ids[c(1:5,15:17)],pathway=ids[c(4:10,16:23)])
args <- c(train,list(sets=sets,held=block(13:24),layers=c(gene="gene",pathway="broad"),
                     provenance="synthetic, independent chromosomes, ALT effects"))
eb <- do.call(prioritizeGWAS,args)
print(eb$ranking$trait$sets)
rr <- do.call(prioritizeGWAS,c(args,list(method="markerR_annotationR",learn=TRUE,
               integration="draw",draws=80,burnin=30,seed=12)))
print(rr$fit$annotation_pip)
print(rr$held$converged)
print(head(rr$ranking$trait$markers))
# Inspect multiple independent long chains before interpreting posterior estimates.
stopifnot(length(rr$held$draw_converged)==24L)
