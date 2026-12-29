# Aggregate-only check of the existing matrix and its aligned EUR map.
library(data.table)
args <- commandArgs(TRUE)
root <- args[1]
g <- file.path(root,"gstat","matrix")
z <- fread(file.path(g,"markers.tsv"),select=1:3,nThread=2)
panels <- fread(file.path(g,"ld.tsv"))
p <- panels[ancestry=="EUR"]
ld <- fread(p$ld_markers,select=1:4,nThread=2)
z[,chr:=as.integer(sub("^chr","",chr))]
ld[,chromosome:=as.integer(sub("^chr","",chromosome))]
ix <- readBin(file.path(g,p$map),"integer",n=nrow(ld),size=4L,endian="little")
stopifnot(length(ix)==nrow(ld),!anyDuplicated(ix),all(ix>0L),all(ix<=nrow(z)),
          all(ld$index==seq_along(ix)-1L),all(ld$marker_id==z$rsids[ix]),
          all(ld$chromosome==z$chr[ix]),all(ld$position_bp==z$pos[ix]))
cat("aligned",nrow(z),nrow(ld),"\n")
for(pop in c("EUR","EAS")){
 d <- fread(file.path(args[2],paste0("GRCh38-",pop,".bed")))
 d[,chr:=as.integer(sub("^chr","",chr))]
 stopifnot(all(d$start<d$stop),all(d[,all(start[-1]==stop[-.N]),by=chr]$V1))
 k <- findInterval(as.double(z$chr)*1e9+z$pos,d$chr*1e9+d$start)
 keep <- k>0 & d$chr[pmax(1L,k)]==z$chr & z$pos<d$stop[pmax(1L,k)]
 k[!keep] <- 0L
 for(i in if(pop=="EUR")c("all","panel") else "all"){
  a <- if(i=="all")k else k[ix]
  counts <- tabulate(a,nrow(d))
  cat(pop,i,length(counts),sum(counts),sum(a==0),sum(counts==0),mean(counts),
      quantile(counts,c(0,.05,.25,.5,.75,.95,1)),"\n")
 }
}
