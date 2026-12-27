# Distinguish provider harmonisation from downstream gact alignment.
library(data.table)
setDTthreads(2)
out <- paste0("orientation-",Sys.getenv("SLURM_JOB_ID"))
stopifnot(dir.create(out),system("sha256sum -c criteria.sha256")==0)
ga <- readRDS("collection/GAlist_replication.rds")
pairs <- fread("pairs.tsv")
stopifnot(setequal(ga$study$accession,pairs$accession))
v <- commandArgs(TRUE)[1]
stopifnot(file.exists(file.path(v,"complete")))
idx <- lapply(c("axis22.tsv","axis1.tsv"),function(s)
    fread(file.path(v,s))$matrix1)
# Match by allele-aware backbone rsID, already checked against positions.
rs <- fread("collection/gstat/matrix/markers.tsv",select="rsids")$rsids
axis <- lapply(idx,function(i)rs[i])
check <- function(i) {
  a <- ga$study$accession[i]
  cat(a,"\n")
  legacy <- pairs[accession==a,family]!="KPRB"
  f <- ga$studyfiles[[ga$study$id[i]]]
  fields <- c("rsids","chr","pos","ea","nea","b","seb","hm_code","beta",
              if(legacy)c("base_pair_location","effect_allele","other_allele") else "hm_coordinate_conversion")
  d <- fread(cmd=paste("gzip -dc",shQuote(f)),sep=",",select=fields,
             na.strings=c("","NA","NaN"),showProgress=FALSE)
  codes <- d[, .N,by=hm_code]
  fwrite(codes,file.path(out,paste0(a,"-codes.tsv")),sep="\t")
  pal <- paste0(d$ea,d$nea) %in% c("AT","TA","CG","GC")
  ok <- is.finite(d$b)&is.finite(d$seb)&d$seb>0
  orient <- d$hm_code %in% 10:13
  safe <- ok & !pal & orient
  # The SSF beta in a modern harmonised file is already oriented.
  sign <- if(legacy)ifelse(d$hm_code %in% c(11,13),-1,1) else 1
  mismatch <- !is.finite(d$beta) | abs(d$b-sign*d$beta)>1e-8
  if(legacy) {
    swap <- d$hm_code %in% c(11,13)
    reverse <- d$hm_code %in% c(12,13)
    allele <- function(x,y) {
      # Legacy GLGC and MAGIC deposits use lower-case nucleotide letters.
      z <- toupper(ifelse(swap,y,x))
      z[reverse] <- chartr("ACGT","TGCA",z[reverse])
      z
    }
    mismatch <- mismatch | d$ea!=allele(d$effect_allele,d$other_allele) |
      d$nea!=allele(d$other_allele,d$effect_allele)
  }
  mismatch[is.na(mismatch)] <- TRUE
  mask <- safe & !mismatch
  coverage <- vapply(axis,function(z)sum(z %in% d$rsids[mask]),integer(1))
  data.table(accession=a,finite=sum(ok),palindromic=sum(ok&pal),
     unoriented=sum(ok&!pal&!orient),mismatches=sum(safe&mismatch),
     provider_flip=sum(safe & d$hm_code %in% c(11,13)),
     position_changed=if(legacy)sum(safe & is.finite(d$base_pair_location) &
        d$pos!=d$base_pair_location) else NA_integer_,
     rs_lookup=if(!legacy)sum(safe & d$hm_coordinate_conversion=="rs",na.rm=TRUE) else NA_integer_,
     liftover=if(!legacy)sum(safe & d$hm_coordinate_conversion=="lo",na.rm=TRUE) else NA_integer_,
     usable22=coverage[1],usable1=coverage[2])
}
q <- rbindlist(lapply(seq_along(ga$study$id),function(i){gc();check(i)}))
fwrite(q,file.path(out,"orientation.tsv"),sep="\t")
print(q)
stopifnot(all(q$mismatches==0),all(q$usable22>0),all(q$usable1>0))
