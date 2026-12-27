# Bounded access and parity checks. No rankings or posterior values are read.
library(gact)
library(data.table)
setDTthreads(2)
t2 <- Sys.getenv("T2")
job <- Sys.getenv("SLURM_JOB_ID")
out <- paste0("verify-",job)
stopifnot(dir.create(out), system("sha256sum -c criteria.sha256")==0)
path <- "collection/gstat/matrix"
m <- openMarkerStat(matrix_dir=path,memory_mb=4096)
s <- as.data.table(m$studies)
ga <- readRDS("collection/GAlist_replication.rds")
inv <- fread("collection/recipes/recipes.tsv")
pairs <- fread("pairs.tsv")
ids <- ga$study$id
ac <- ga$study$accession
stopifnot(identical(ids,s$study_id), !anyDuplicated(ac), all(ac %in% pairs$accession),
          all(s$ancestry=="EUR"),all(s$ld_map=="ld-EUR.u32le.bin"),m$rows==11968809)
for (name in c("markers.tsv",s$ld_map[1])) {
 stopifnot(system2("cmp",c("-s",file.path(path,name),
           file.path(Sys.getenv("db"),"gstat/matrix",name)))==0)
}
map <- readBin(file.path(path,s$ld_map[1]),integer(),11620156,endian="little")
axes <- fread(file.path(path,"markers.tsv"))
stopifnot(length(map)==11620156,!anyDuplicated(map),all(map>=1 & map<=m$rows),
          nrow(axes)==m$rows,!anyDuplicated(axes$rsids))
krows <- lapply(c(22L,1L),function(chr) {
 base <- file.path(t2,paste0("compact",chr))
 f <- file.path(base,"finite/rows")
 rows <- readBin(f,integer(),file.size(f)/4,endian="little")
 a <- fread(file.path(base,"markers.tsv"),header=FALSE,select=1:6)[rows+1]
 global <- rows + if(chr==22)11456658L else 0L
 r <- map[global+1L]
 stopifnot(!is.unsorted(rows,strictly=TRUE),all(a$V1==global),all(a$V3==paste0("chr",chr)),
   all(axes$chr[r]==chr),all(axes$rsids[r]==a$V2),all(axes$pos[r]==a$V4),
   all(axes$ea[r]==a$V5),all(axes$nea[r]==a$V6))
 fwrite(data.table(local0=seq_along(r)-1L,row0=rows,ld0=global,matrix1=r),
        file.path(out,paste0("axis",chr,".tsv")),sep="\t")
 r
})
x <- readRDS(file.path(t2,"frozen25/data.rds"))
h <- x$h
ix <- match(h$rsids,axes$rsids)
stopifnot(!anyNA(ix),all(axes$chr[ix]==h$chr),!anyDuplicated(ix),nrow(h)==nrow(x$Z))
# Use the frozen T2 gcorr executable and its exact column-major input protocol.
cross <- function(z,j,N,a,cap=80L) {
 Z <- cbind(x$Z[,j],z[ix])
 ok <- rowSums(!is.finite(Z)|abs(Z)>sqrt(cap))==0
 nr <- sum(ok)
 stopifnot(nr>100000)
 blocks <- as.integer(factor(paste(h$chr[ok],floor((seq_len(nr)-1)*160/nr))))-1L
 f <- tempfile(tmpdir=out)
 con <- file(f,"wb")
 put <- function(v)writeBin(v,con,endian="little")
 put(as.integer(c(nr,2,max(blocks)+1)))
 put(as.double(h$ld_score[ok]))
 put(as.double(h$weight_ld[ok]))
 put(blocks)
 put(as.double(x$N[j]))
 put(as.double(Z[ok,1]))
 put(as.double(N))
 put(as.double(Z[ok,2]))
 close(con)
 dest <- file.path(out,paste0(a,"-",cap,"-ldsc.csv"))
 stopifnot(system2(file.path(t2,"correlate-14498611"),c(f,dest))==0)
 unlink(f)
 d <- fread(dest)[i==1 & j==2]
 stopifnot(nrow(d)==1,is.finite(d$intercept),d$se_intercept>0)
 list(n=nr,b=d$intercept,se=d$se_intercept)
}
check <- function(k) {
 id <- ids[k]
 a <- ac[k]
 cat("Checking",a,"\n")
 pair <- pairs[accession==a]
 row <- inv[accession==a]
 stopifnot(nrow(pair)==1,nrow(row)==1,pair$trait==colnames(x$Z)[pair$column],
   row$build=="GRCh38",row$type=="quantitative",
   tools::md5sum(file.path("collection/download",row$filename))==row$input_md5)
 z <- as.vector(readMarkerStat(m,studyID=id))
 con <- file(file.path(path,"z.f64.bin"),"rb")
 seek(con,(k-1)*8*m$rows)
 raw <- readBin(con,"double",m$rows,endian="little")
 close(con)
 stopifnot(identical(raw,z),!any(is.infinite(z)),sum(is.finite(z))==s$observed[k])
 recipe <- jsonlite::read_json(file.path("collection/recipes",row$recipe_file))
 src <- unlist(recipe$mapping)
 bp <- pair$family=="KPRB"
 keep <- unique(c("rsids","chr","pos","ea","nea","b","seb","p","eaf","n",if(bp)"INFO",
                  src[intersect(names(src),c("ea","nea","b","seb","eaf"))]))
 d <- fread(cmd=paste("gzip -dc",shQuote(ga$studyfiles[[id]])),sep=",",select=keep,
            na.strings=c("NA","NaN",""),showProgress=FALSE)
 r <- match(d$rsids,axes$rsids)
 flip <- d$ea==d[[src["nea"]]] & d$nea==d[[src["ea"]]]
 direct <- d$ea==d[[src["ea"]]] & d$nea==d[[src["nea"]]]
 stopifnot(!anyNA(r),!anyDuplicated(r),all(d$chr==axes$chr[r]),all(d$pos==axes$pos[r]),
   all(d$ea==axes$ea[r]),all(d$nea==axes$nea[r]),all(flip!=direct),
   all(d$p>=0 & d$p<=1),all(is.na(d$eaf)|(d$eaf>=0 & d$eaf<=1)),
   all(is.na(d$n)|d$n>0))
 valid <- is.finite(d$b)&is.finite(d$seb)&d$seb>0
 obs <- is.finite(z)
 stopifnot(sum(valid)==sum(obs), all(obs[r[valid]]),
   all(abs(z[r[valid]]-d$b[valid]/d$seb[valid])<1e-7),
   all(abs(d$b[valid]-ifelse(flip[valid],-1,1)*d[[src["b"]]][valid])<1e-9),
   all(abs(d$seb[valid]-d[[src["seb"]]][valid])<1e-9))
 if("eaf" %in% names(src) && any(is.finite(d$eaf))) {
   f <- d[[src["eaf"]]]
   ok <- is.finite(d$eaf)
   stopifnot(all(abs(d$eaf[ok]-ifelse(flip[ok],1-f[ok],f[ok]))<1e-7))
 }
 nchr <- uniqueN(d$chr[valid & d$chr %in% 1:22])
 kr <- vapply(krows,function(rr) {
   v <- as.vector(readMarkerStat(m,rows=rr,studyID=id))
   stopifnot(identical(v,z[rr]))
   sum(is.finite(v))
 },integer(1))
 ld <- cross(z,pair$column,row$study_n_total,a)
 # Secondary sensitivity only. Do not change the primary review gate.
 tight <- cross(z,pair$column,row$study_n_total,a,40L)
 loose <- cross(z,pair$column,row$study_n_total,a,160L)
 u <- z[obs]
 q <- data.table(accession=a,study_id=id,discovery=x$accession[pair$column],
   input_md5=row$input_md5,study_n=row$study_n_total,aligned=nrow(d),flipped=sum(flip),
   finite=sum(obs),eur=sum(obs[map]),autosomes=nchr,k22=kr[1],k1=kr[2],
   eaf=sum(is.finite(d$eaf)),variant_n=sum(is.finite(d$n)),mean_z=mean(u),sd_z=sd(u),
   hm3=ld$n,intercept=ld$b,se=ld$se,digest=as.character(openssl::sha256(serialize(z,NULL))))
 q[, `:=`(n40=tight$n,b40=tight$b,se40=tight$se,n160=loose$n,b160=loose$b,se160=loose$se)]
 q[,info_below_08:=if(bp)sum(!is.finite(d$INFO)|d$INFO<.8) else NA_integer_]
 q[,max_n:=if(any(is.finite(d$n)))max(d$n,na.rm=TRUE) else NA_real_]
 q[,sparse:=finite < m$rows/2]
 q[,review:=finite<1e6 | autosomes!=22 | min(k22,k1)<10000 |
     abs(mean_z)>.1 | sd_z<.7 | sd_z>3 | abs(intercept)>3*se]
 if(bp && q$info_below_08>0) q[,review:=TRUE]
 fwrite(q,file.path(out,paste0(a,".tsv")),sep="\t")
 print(q)
 q
}
qc <- rbindlist(lapply(seq_along(ids),function(i){gc();check(i)}))
closeMarkerStat(m)
stopifnot(!anyDuplicated(qc$digest))
fwrite(qc,file.path(out,"qc.tsv"),sep="\t")
if(setequal(ac,pairs$accession)){
 readMarkerStatExample <- function(){
   mat <- openMarkerStat(matrix_dir=path,memory_mb=4096)
   on.exit(closeMarkerStat(mat))
   id <- qc[accession=="GCST90992861",study_id]
   z <- readMarkerStat(mat,rows=head(krows[[1]],4096),studyID=id)
   stopifnot(nrow(z)==4096,identical(colnames(z),id))
 }
 readMarkerStatExample()
 stopifnot(file.create(file.path(out,"complete")))
}
