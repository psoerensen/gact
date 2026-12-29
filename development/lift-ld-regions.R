# Release-only. From the gact root run Rscript development/lift-ld-regions.R hg19ToHg38.over.chain.gz
library(data.table)
source("R/gwas_liftover.R")
source("R/build_reference.R")
chain <- commandArgs(TRUE)[1]
stopifnot(unname(tools::md5sum(chain)) == .gact_liftover_sources()$chain$md5)
blocks <- .gact_read_liftover_chain(chain)
for (pop in c("EUR", "EAS")) {
  path <- function(build) file.path("inst/extdata/ld-regions", paste0(build, "-", pop, ".bed"))
  d <- fread(path("GRCh37"), sep="\t")
  d[, chr := sub("^chr", "", chr)]
  stopifnot(identical(unique(d$chr), as.character(1:22)), all(d$start < d$stop),
            all(d[, all(start[-1L] == stop[-.N]), by=chr]$V1))
  # Lift the same marker-position cut once on both sides of each boundary.
  cuts <- d[, .(pos=c(start, tail(stop, 1L))), by=chr]
  h <- blocks[cuts, on=.(chr, lo<=pos, hi>=pos), allow.cartesian=TRUE,
              .(chr=i.chr, pos=i.pos, target_chr, reversed,
                bp=ifelse(reversed, offset-i.pos, offset+i.pos))]
  stopifnot(nrow(h)==nrow(cuts), identical(h$pos,cuts$pos), identical(h$chr,cuts$chr))
  print(h[is.na(bp) | chr!=target_chr | reversed])
  bad <- h[is.na(bp) | chr!=target_chr]
  stopifnot(nrow(bad)==2L, identical(bad$chr,c("1","18")),
            bad$pos[1L]==if(pop=="EUR")148361253L else 142545956L,
            bad$pos[2L]==78017158L, is.na(bad$bp[2L]))
  # Merge across the unplaceable chr1 cut. Clip the missing terminal
  # exclusive stop to one past the last aligned chr18 source base.
  h <- h[!(chr=="1" & pos==bad$pos[1L])]
  end <- blocks[chr=="18" & target_chr=="18" & hi<78017158L][which.max(hi)]
  stopifnot(end$hi==78017154L,!end$reversed)
  h[chr=="18" & pos==78017158L, bp:=end$hi+end$offset+1L]
  stopifnot(all(h$bp>0L),all(h[,all(diff(bp)>0),by=chr]$V1))
  out <- h[,.(start=bp[-.N],stop=bp[-1L]),by=chr]
  stopifnot(nrow(out)==nrow(d)-1L,all(out[,all(start[-1L]==stop[-.N]),by=chr]$V1))
  out[,chr:=paste0("chr",chr)]
  fwrite(out,path("GRCh38"),sep="\t",eol="\n")
}
