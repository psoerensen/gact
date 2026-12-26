# Execute the installed gact adaptive annotation workflow.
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
result <- gact::prioritizeGWAS(S,C,members,"simulated aligned regional blocks",
                               method="adaptive",V=V,seed=271115L)
p <- result$fit$pip[,1]
stopifnot(length(p)==m, all(is.finite(p)),all(p>=0 & p<=1))
status <- result$fit$converged
cat(mean((p-active)^2),mean(p[reg==1]),mean(p[reg==0]),
    if(is.null(status)) -1 else as.integer(all(status)),"\n")
