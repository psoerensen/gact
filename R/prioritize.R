#' Rank markers and overlapping sets with aligned reference LD scores
#'
#' Experimental, bounded complete score blocks. See the worked example in
#' inst/examples/prioritize.R. LD and score alleles must already agree.
#' @export
prioritizeGWAS <- function(scores, ld, sets, provenance, method="adaptive",
                           held=NULL, V=NULL, layers=NULL, ridge=NULL,
                           sampler="integrated", learn=FALSE, integration="mean",
                           draws=300L, burnin=100L, seed=1L, iterations=240L,
                           memory_mb=512) {
  if(!requireNamespace("gbayes",quietly=TRUE)||
     !"gbayes_statistics"%in%getNamespaceExports("gbayes"))
    stop("Install standalone gbayes with profile support.")
  scalar <- function(x,values) is.character(x)&&length(x)==1L&&x%in%values
  valid <- function(x) is.character(x)&&length(x)>0&&!anyNA(x)&&all(nzchar(x))&&!anyDuplicated(x)
  if(!scalar(method,c("adaptive","markerC_annotationC","markerR_annotationC",
                     "markerC_annotationR","markerR_annotationR"))||
     !scalar(sampler,c("integrated","augmented","alternate"))||
     !scalar(integration,c("mean","moment","draw"))||
     !is.logical(learn)||length(learn)!=1L||is.na(learn))stop("Invalid model or sampler.")
  if(method=="adaptive"&&(learn||sampler!="integrated"||integration!="mean"))
    stop("Adaptive EB has no annotation draws or sampler options.")
  if(is.null(held)&&integration!="mean")stop("Propagation requires a held block.")
  traits <- colnames(scores)
  if(!valid(traits)||!is.list(sets)||!valid(names(sets)))stop("Label traits and sets.")
  nt <- length(traits)
  if(is.null(V)){
    if(nt!=1L)stop("Supply a labelled sampling covariance for multiple traits.")
    V <- matrix(1,1,1,dimnames=list(traits,traits))
  }
  block <- function(y,C){
    ids <- rownames(y)
    if(!is.matrix(y)||!is.numeric(y)||any(!is.finite(y))||!valid(ids)||
       !identical(colnames(y),traits)||!is.matrix(C)||!is.numeric(C)||
       !identical(dimnames(C),list(ids,ids))||any(!is.finite(C))||
       any(abs(diag(C)-1)>1e-8))stop("Require aligned finite scores and unit-diagonal LD.")
    ids
  }
  train <- block(scores,ld)
  test <- if(!is.null(held))block(held$scores,held$ld) else character()
  if(length(intersect(train,test)))stop("Training and held markers overlap.")
  if(any(!vapply(sets,function(x)is.character(x)&&!anyNA(x)&&!anyDuplicated(x)&&
      all(x%in%c(train,test)),TRUE)))stop("Invalid or unknown set members.")
  if(!all(vapply(sets,function(x)any(x%in%train),TRUE)))
    stop("Every fitted set needs training support.")
  labels <- names(sets);k <- length(labels)
  if(is.null(layers))layers <- stats::setNames(rep("global",k),labels)
  if(!identical(names(layers),labels)||!is.character(layers)||anyNA(layers)||any(!nzchar(layers)))
    stop("Supply named layers in set order.")
  if(is.null(ridge))ridge <- stats::setNames(rep(32,k),labels)
  if(!identical(names(ridge),labels)||!is.numeric(ridge)||any(!is.finite(ridge)|ridge<=0))
    stop("Invalid ridge penalties.")
  if(any(!vapply(list(draws,burnin,iterations,seed),function(x)is.numeric(x)&&length(x)==1L&&
     is.finite(x)&&x>=0&&x==floor(x)&&x<=.Machine$integer.max,TRUE))||draws<1||iterations<1)
    stop("Invalid sampling budget.")
  bytes <- floor(.gact_positive(memory_mb,"memory_mb")*1024^2)
  load <- matrix(1,nt,1,dimnames=list(traits,"shared"))
  if(nt>1L){
    private <- diag(nt);colnames(private) <- paste0("private_",traits)
    load <- cbind(load,private)
  }
  rownames(load) <- traits
  r <- ncol(load)
  reserve <- 64*as.double(k)*r*(if(method=="adaptive")1 else draws)+
    192*(length(scores)+length(held$scores))+16*sum(as.double(lengths(sets)))
  if(bytes<=reserve)stop("Insufficient platform memory budget.")
  markerR <- method=="adaptive"||startsWith(method,"markerR")
  annR <- endsWith(method,"annotationR")
  broad <- layers=="broad"
  prior <- list(members=lapply(sets,intersect,y=train),loadings=load,
    rho=matrix(ifelse(broad,.12,.012)/r,k,r,dimnames=list(labels,colnames(load))),
    offset=stats::setNames(rep(stats::qnorm(.1),nt),traits),
    variance=stats::setNames(rep(1,nt),traits),variance_rho=stats::setNames(.08*broad,labels),
    log_multiplier=stats::setNames(rep(1.5,k),labels),
    scales=if(markerR)c(.09,.9,9) else 2.115,weights=if(markerR)c(.5,.3,.2) else 1,
    trace_annotations=method!="adaptive")
  groups <- unique(layers)
  plan <- if(method=="adaptive")list(engine="adaptive",ridge=ridge,iterations=iterations) else
    list(engine="posterior",strata=if(learn)rep(match(layers,groups),each=r) else rep(1,k*r),
      alpha=if(learn)rep(1,length(groups)) else numeric(),
      beta=if(learn)ifelse(groups=="broad",7,80)*r else numeric(),
      scales=if(annR)c(.1,1,4) else .85,weights=if(annR)c(.5,.4,.1) else 1,
      learn_marker=learn,learn_weights=learn,competition=FALSE,
      marginal_every=switch(sampler,integrated=1L,augmented=0L,alternate=2L))
  run <- function(y,C,a,b)gbayes::gbayes_statistics(C,y,NULL,V,NULL,provenance,
    "annotation_selection",a,list(platform=b,draws=draws,burnin=burnin,seed=seed,
                                  memory_limit_bytes=floor(bytes-reserve)))
  fit <- run(scores,ld,prior,plan)
  target <- fit
  if(length(test)){
    target <- .project_gwas(fit,held,sets,prior,run,integration,draws)
  }
  rank <- lapply(seq_len(nt),function(i){
    p <- target$pip[,i];names(p) <- rownames(target$pip)
    peak <- vapply(sets,function(x){
      z <- intersect(x,names(p))
      if(length(z))max(p[z]) else NA_real_
    },0.)
    list(markers=sort(p,decreasing=TRUE),sets=sort(peak,decreasing=TRUE,na.last=TRUE))
  })
  names(rank) <- traits
  list(model=method,experimental=TRUE,fit=fit,held=if(length(test))target,
       integration=integration,ranking=rank,layers=layers,provenance=provenance)
}

.project_gwas <- function(fit,held,sets,prior,run,integration,draws){
  ids <- rownames(held$scores);nt <- ncol(held$scores)
  prior$members <- lapply(sets,intersect,y=ids)
  ix <- lapply(prior$members,match,table=ids)
  adaptive <- !is.null(fit$inclusion)
  marker <- fit$posterior$marker_draws
  prediction <- function(b){
    a <- prior
    eta <- h <- held$scores*0
    shift <- 0
    if(length(marker)){
      z <- marker[[b]]
      shift <- z[1];a$scales <- prior$scales*z[2];a$weights <- z[-(1:2)]
    }
    eta[] <- prior$offset[1]+shift
    for(j in seq_along(ix)){
      rows <- ix[[j]]
      if(!length(rows))next
      if(adaptive){
        delta <- rep(fit$inclusion[j],nt);v <- fit$log_scale[j]
      }else{
        theta <- vapply(fit$annotation_draws[j,,drop=FALSE],function(x)x[b],0.)
        delta <- drop(a$loadings%*%theta)
        v <- fit$variance_draws[[j]][b]*a$log_multiplier[j]
      }
      for(u in seq_len(nt))eta[rows,u] <- eta[rows,u]+delta[u]
      h[rows,] <- h[rows,]+v
    }
    list(eta=eta,h=h,a=a)
  }
  clips <- 0L
  apply_one <- function(x){
    clips <<- clips+sum(abs(x$eta)>=8)
    x$eta[] <- pmax(-7.999999,pmin(x$eta,7.999999))
    run(held$scores,held$ld,x$a,list(engine="project",eta=x$eta,log_scale=x$h))
  }
  if(integration=="draw"){
    keys <- floor((seq_len(min(draws,24))-.5)*draws/min(draws,24))+1L
    pi <- mu <- second <- prob <- held$scores*0
    ok <- logical(length(keys))
    for(i in seq_along(keys)){
      y <- apply_one(prediction(keys[i]))
      pi <- pi+y$pip;mu <- mu+y$mean;prob <- prob+y$prior_probability
      second <- second+y$variance+y$mean^2
      ok[i] <- y$converged
    }
    n <- length(keys)
    result <- list(pip=pi/n,mean=mu/n,variance=second/n-(mu/n)^2,
                   prior_probability=prob/n,converged=all(ok),draw_converged=ok)
  }else{
    n <- if(adaptive)1L else draws
    eta <- h <- second <- held$scores*0
    for(b in seq_len(n)){
      x <- prediction(b)
      eta <- eta+x$eta/n;second <- second+x$eta^2/n;h <- h+x$h/n
    }
    if(integration=="moment")eta <- eta/sqrt(1+pmax(0,second-eta^2))
    if(length(marker)){
      z <- colMeans(do.call(rbind,marker))
      prior$scales <- prior$scales*z[2];prior$weights <- z[-(1:2)]
    }
    result <- apply_one(list(eta=eta,h=h,a=prior))
  }
  result$bounded_predictors <- clips
  result
}
