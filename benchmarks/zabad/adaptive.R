# Single-trait counterpart of the gact adaptive annotation prior.
args <- commandArgs(TRUE)
k <- as.integer(args[1])
m <- k*as.integer(args[2])
con <- file("stdin","rb")
blocks <- array(readBin(con,"double",k*m),c(k,k,m/k))
z <- readBin(con,"double",m)
reg <- readBin(con,"double",m)
active <- readBin(con,"double",m)
close(con)
stopifnot(length(active)==m, all(reg %in% 0:1),length(unique(reg))==2L)
ids <- paste0("m",seq_len(m))
C <- matrix(0,m,m,dimnames=list(ids,ids))
for(i in seq_len(m/k)){
  ix <- seq_len(k)+k*(i-1)
  C[ix,ix] <- blocks[,,i]
}
S <- matrix(z,m,1,dimnames=list(ids,"sim"))
V <- matrix(1,1,1,dimnames=list("sim","sim"))
members <- list(regulatory=ids[reg==1],background=ids[reg==0])
labels <- names(members)
prior <- list(members=members,loadings=matrix(1,1,1,dimnames=list("sim","shared")),
              rho=matrix(.012,2,1,dimnames=list(labels,"shared")),
              offset=c(sim=qnorm(.1)),variance=c(sim=1),
              variance_rho=setNames(c(0,0),labels),log_multiplier=setNames(c(1.5,1.5),labels),
              scales=c(.09,.9,9),weights=c(.5,.3,.2),trace_annotations=FALSE)
plan <- list(engine="adaptive",ridge=setNames(c(32,32),labels),iterations=240L)
fit <- gbayes::gbayes_statistics(C,S,NULL,V,NULL,"simulated aligned regional blocks",
  "annotation_selection",prior,list(platform=plan,draws=300L,burnin=100L,seed=271115L,
                                    memory_limit_bytes=536870912))
p <- fit$pip[,1]
stopifnot(length(p)==m, all(is.finite(p)),all(p>=0 & p<=1))
cat(mean((p-active)^2),mean(p[reg==1]),mean(p[reg==0]),as.integer(isTRUE(fit$converged)),"\n")
