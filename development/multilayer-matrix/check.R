args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
dyn.load(normalizePath(args[1]));source(args[2])
dir.create(args[3],recursive=TRUE,showWarnings=FALSE)
near <- function(x,y,tol=1e-10) {
  stopifnot(identical(dim(x),dim(y)),all(is.finite(x)),all(is.finite(y)))
  error <- max(abs(x-y),0)
  stopifnot(error <= tol*max(1,max(abs(y))))
  invisible(error)
}
reject <- function(expr) stopifnot(inherits(tryCatch({force(expr);NULL},error=identity),"error"))
set.seed(20261224)
ids <- paste0("g",seq_len(131))
sets <- list(empty=character(),sparse=ids[c(1,63,64,65,131)],
             run=ids[12:81],dense=ids[c(1:100,120:131)],constant=ids)
x <- matrix(0,131,5,dimnames=list(ids,names(sets)))
for(j in seq_along(sets))x[sets[[j]],j]<-1
y <- matrix(rnorm(131*3),131,3,dimnames=list(ids,paste0("t",1:3)))
b <- matrix(rnorm(15),5,3,dimnames=list(names(sets),colnames(y)))
ops <- lapply(c("sparse","packed","runs","adaptive","dense"),function(layout)
  annotation_operator(sets,ids,layout,assembly="synthetic",provenance="seed 20261224"))
for(op in ops) for(team in c(1L,4L)) {
  near(op_product(op,y,TRUE,team),crossprod(x,y))
  near(op_product(op,b,FALSE,team),x%*%b)
  near(op_cross(op,threads=team),crossprod(x))
  near(op_extract(op,rev(ids[c(1,64,65,131)])),x[rev(ids[c(1,64,65,131)]),,drop=FALSE])
}
for(a in ops) for(bop in ops) near(op_cross(a,bop),crossprod(x))
reject(op_product(ops[[1]],replace(y,1,NA_real_)))
reject(annotation_operator(list(bad=ids[c(1,1)]),ids,assembly="synthetic",provenance="negative"))
reject(annotation_operator(list(bad="unknown"),ids,assembly="synthetic",provenance="negative"))
reject(op_extract(ops[[1]],ids[c(1,1)]))
reject(op_transform(ops[[1]]))

weights <- lapply(sets,function(s) runif(length(s),-.7,1.3))
weighted <- x
for(j in seq_along(sets))weighted[sets[[j]],j]<-weights[[j]]
for(layout in c("sparse","dense")) {
 op <- annotation_operator(sets,ids,layout,weights,assembly="synthetic",provenance="signed synthetic weights")
 near(op_product(op,y),crossprod(weighted,y))
 near(op_product(op,b,FALSE),weighted%*%b)
 near(op_cross(op),crossprod(weighted))
}
smallsets <- sets[c("sparse","run","dense")]
op <- annotation_operator(smallsets,ids,assembly="synthetic",provenance="transforms")
raw <- x[,names(smallsets)]
for(center in c(FALSE,TRUE))for(scale in c(FALSE,TRUE)) {
 w <- seq(.5,1.5,length.out=length(ids))
 transformed <- op_transform(op,center,scale,w)
 explicit <- scale(raw,center=center,scale=scale)*sqrt(w)
 near(transform_product(transformed,y),crossprod(explicit,y))
 coeff <- b[names(smallsets),,drop=FALSE]
 near(transform_product(transformed,coeff,FALSE),explicit%*%coeff)
}

# Arithmetic composition counts repeated paths; union membership has another estimand.
links <- list(p1=c("sparse","run"),p2=c("run","dense"))
g <- annotation_operator(links,names(smallsets),assembly="synthetic",provenance="composition")
G <- op_extract(g,g$rows)
near(composed_transpose(op,g,y),crossprod(raw%*%G,y))
stopifnot(any(raw%*%G>1))

# Coordinate score/residual update evaluated through native compressed products.
r <- y;column <- "run";delta <- c(.1,-.2,.3)
score <- op_product(op,r)
change <- matrix(0,3,3,dimnames=list(op$columns,colnames(y)));change[column,]<-delta
r <- r-op_product(op,change,FALSE)
near(r,y-raw[,column]%o%delta)
near(op_product(op,r),crossprod(raw,r))

# Existing FP64 file convention, arbitrary study order, masked values preserved.
f <- file.path(args[3],"z.f64.bin");disk <- y;disk[17,2]<-NaN
connection <- file(f,"wb");writeBin(as.double(disk),connection,size=8,endian="little");close(connection)
at <- c(64:67,1:3,131L);traits <- c(3L,2L)
read <- read_z_region(f,131L,3L,at,traits)
stopifnot(identical(unname(read),unname(disk[at,traits,drop=FALSE])))
cat("PASS binary layouts, mixed cross-products, weighted/dense, transforms, composition, updates, extraction, missingness and FP64 reads\n")
