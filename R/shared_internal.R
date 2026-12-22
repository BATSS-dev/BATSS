# Internal functions shared by batss.glm and batss.surv

#' @noRd
batss.check.args = function(model, var, RAR, eff.arm, eff.trial, fut.arm, fut.trial){
  if (!is.character(model) && !plyr::is.formula(model))
    stop("invalid 'model' argument")
  if (!is.list(var) || !all(sapply(var,is.function)))
    stop("'var' must be a list of functions")
  if ((!is.null(RAR) && !(is.function(RAR))) ||
      (!is.null(eff.arm) && !(is.function(eff.arm))) || (!is.null(eff.trial) && !(is.function(eff.trial))) ||
      (!is.null(fut.arm) && !(is.function(fut.arm))) || (!is.null(fut.trial) && !(is.function(fut.trial))))
    stop("'RAR', 'eff.arm', 'eff.trial', 'fut.arm', 'fut.trial' must be functions or NULL")
  # trial stopping rules
  if(is.null(eff.trial) && !is.null(eff.arm)){
    eff.trial = function(eff.target){all(eff.target)}
  }
  if(is.null(fut.trial) && !is.null(fut.arm)){
    fut.trial = function(fut.target){all(fut.target)}
  }
  list(eff.trial = eff.trial, fut.trial = fut.trial)
}

#' @noRd
batss.check.design = function(N, prob0, which, n.par){
  if (!is.numeric(N) || length(N)!=1 || is.na(N) || N <= 0)
    stop("total sample size 'N' must be a positive scalar")
  if (N != round(N))
    stop("'N' must be an integer")
  if (!is.numeric(prob0) || is.null(names(prob0)) || any(names(prob0)=="") || anyNA(prob0) || any(prob0 < 0))
    stop("'prob0' must be a named vector of non-negative values")
  if (any(prob0 == 0))
    stop("each group in 'prob0' must have a positive allocation (remove a group from 'prob0' to exclude it)")
  if (N < length(prob0))
    stop("'N' must be at least the number of groups in 'prob0'")
  if (length(which)>n.par)
    stop("number of targets greater than number of parameters")
  if (all(prob0 >= 0) && all(prob0 < 1) && abs(sum(prob0)-1) > sqrt(.Machine$double.eps))
    warning("sum of 'prob0' not equal to 1")
  invisible(NULL)
}

#' @noRd
batss.check.interim = function(recruited, N, delayed){
  if (is.null(recruited)) return(NULL)
  if (!is.numeric(unlist(recruited)))
    stop("'interim$recruited' must be a (list of) numeric vector(s)")
  if (any(unlist(recruited) < 0))
    stop("negative interim recruitment numbers not allowed")
  if (sum(!is.na(match(c("m0","m"),names(recruited))))==2){
    # grid m0, m0+m, ...: shorthand for seq(m0, N, m)
    m0 = recruited$m0
    m  = recruited$m
    if (length(m0)!=1 || length(m)!=1 || m0 <= 0 || m <= 0)
      stop("'m0' and 'm' must be positive")
    if (m0 != round(m0) || m != round(m))
      stop("'m0' and 'm' must be integers")
    if (m0 > N){
      warning("some interim analyses are outside the maximum sample size and will be ignored")
      return(numeric(0))
    }
    size_look = seq(m0, N, m)
    # a grid point at N is the final look, unless outcomes are delayed
    if (!delayed) size_look = size_look[size_look < N]
    return(size_look)
  }
  size_look = unlist(recruited)
  if (any(size_look == 0))
    stop("'interim$recruited' values must be positive")
  if (any(size_look != round(size_look)))
    stop("'interim$recruited' values must be integers")
  if (any(duplicated(size_look)))
    stop("'interim$recruited' values must be distinct")
  if (is.unsorted(size_look)){
    warning("'interim$recruited' was not in increasing order and has been sorted")
    size_look = sort(size_look)
  }
  # values above N are ignored; a value at N is an end-of-recruitment analysis
  # when outcomes are delayed, otherwise it would repeat the final analysis
  outside = if (delayed) size_look > N else size_look >= N
  if (any(outside)){
    warning("some interim analyses are outside the maximum sample size and will be ignored")
    size_look = size_look[!outside]
  }
  size_look
}

#' @noRd
batss.check.delta = function(delta.eff, delta.fut, delta.RAR, eff.arm, fut.arm, n.look){
  # none
  if(identical(delta.fut,delta.eff)){
    twodelta = FALSE
    if (length(delta.eff)==1) delta.eff = delta.fut = rep(delta.eff,n.look)
    if (length(delta.eff)!=n.look) stop("length of delta not equal to number of looks")
  }else{
    # both
    if(!(is.null(eff.arm) || is.null(fut.arm))){
      twodelta = TRUE
      # efficacy
      if(length(delta.eff)==1){
        delta.eff = rep(delta.eff,n.look)
      }else{if(length(delta.eff)!=n.look){
        stop("length of delta not equal to number of looks")
      }}
      # futility
      if(length(delta.fut)==1){
        delta.fut = rep(delta.fut,n.look)
      }else{if(length(delta.fut)!=n.look){
        stop("length of delta not equal to number of looks")
      }}
    # one
    }else{
      twodelta = FALSE
      tmp <- if (is.null(fut.arm)) delta.eff else delta.fut
      if(length(tmp)==1){
        tmp = rep(tmp,n.look)
      }else{if(length(tmp)!=n.look){
        stop("length of delta not equal to number of looks")
      }}
      delta.eff = delta.fut = tmp
    }
  }
  if (length(delta.RAR)==1) delta.RAR = rep(delta.RAR,n.look)
  if (length(delta.RAR)!=n.look) stop("length of delta.RAR not equal to number of looks")
  list(delta.eff = delta.eff, delta.fut = delta.fut, delta.RAR = delta.RAR, twodelta = twodelta)
}

# var.gen: the 'var' functions generating covariates (glm: var[-1], surv: var)
# lead:    names of the leading columns (glm: the outcome, surv: time and status)
#' @noRd
batss.setup.var = function(model, var.gen, var.control, prob0, m, n, lead){
  prob = NULL                                 # bound in env0 (avoids an R CMD check note)
  env0 = new.env(parent = parent.frame())
  assign("m", m, envir = env0)
  assign("n", n, envir = env0)
  assign("prob", prob0, envir = env0)
  assign("var.control", var.control, envir = env0)
  covar <- vector("list",length(var.gen))
  for (ii in 1:length(var.gen)) {
    tmp_nam <- names(var.gen)[ii]
    args_ <- plyr::.(n=n,m=m,prob=prob)
    if (tmp_nam %in% names(var.control)) args_ <- c(args_, var.control[[tmp_nam]])
    covar[[ii]] <- R.utils::doCall(var.gen[[ii]], envir = env0, args = args_)
    if (is.matrix(covar[[ii]])) colnames(covar[[ii]]) <- paste0(tmp_nam,1:dim(covar[[ii]])[2])
  }
  id.cov <- c()
  for (ii in 1:length(covar)) {
    if (is.matrix(covar[[ii]])) {
      id.cov <- c(id.cov,colnames(covar[[ii]]))
    } else {
      id.cov <- c(id.cov,names(var.gen)[ii])
    }
  }
  if(any(!is.element(unique(all.vars(model)),c(lead,id.cov)))){
    stop("all variables in the model formula must have a generating function in the 'var' list")
  }
  if(any(sapply(covar,NROW)!=m)){stop("each 'var' function must return 'm' values (or a matrix with 'm' rows)")}
  m0 = m
  data <- as.data.frame(matrix(NA,m0,length(lead)+length(id.cov),
                               dimnames=list(paste0("1-",1:m0),c(lead,id.cov))))
  pos.col <- length(lead)+1
  for (var.count in 1:length(covar)){
    if (!is.matrix(covar[[var.count]])) {
      data[,pos.col] = covar[[var.count]]
      pos.col <- pos.col+1
    } else {
      for (jj in 1:dim(covar[[var.count]])[2]) {
        data[,pos.col] = covar[[var.count]][,jj]
        pos.col <- pos.col+1
      }
    }
  }
  list(data = data, id.cov = id.cov)
}

#' @noRd
batss.setup.group = function(data, model, groupvar){
  n.group  = nlevels(data[,groupvar])
  id.group = data.frame(pos = 1:n.group,
                        id = levels(data[,groupvar]),
                        reference = levels(data[,groupvar])==levels(data[,groupvar])[1],
                        active = TRUE,
                        row.names = levels(data[,groupvar]))
  # define covariate name corresponding to group
  tmp = labels(terms(model))
  whichw = rep(FALSE,length(tmp))
  for(pw in 1:length(tmp)){
    if(is.element(tmp[pw],names(data)) && is.factor(data[,tmp[pw]])){
      whichw[pw] = all(!is.na(match(id.group$id,levels(data[,tmp[pw]]))))&
                   all(!is.na(match(levels(data[,tmp[pw]]),id.group$id)))
    }
  }
  if(sum(whichw)==1){
    groupvar = tmp[whichw]
  }else{
    if(sum(whichw)==0){
      stop("the variable corresponding to the treatment isn't the expected factor")
    }else{
      stop("2 factors share the same levels")
    }
  }
  list(id.group = id.group, n.group = n.group, groupvar = groupvar)
}

#' @noRd
batss.setup.target = function(X, data, model, groupvar, id.group, which, alternative){
  if (!is.numeric(which) || any(!is.element(which, 1:ncol(X))))
    stop("'which' must index parameters of the model")
  n.target  = length(which)
  if (!all(is.element(alternative, c("greater","less"))))
    stop("'alternative' must be 'greater' or 'less'")
  if(length(alternative)==1){alternative=rep(alternative,n.target)
  }else{if(length(alternative)!=n.target){stop("length(alternative)!=n.target")}}
  id.target = data.frame(pos = NA,
                         id  = colnames(X)[which],
                         alternative = alternative,
                         group = NA, active = TRUE,
                         look = NA, efficacy = NA, futility = NA,
                         low = NA, mid = NA, high = NA,
                         row.names =  colnames(X)[which])
  # every row of 'data' with every group, so that a group absent from the initial draw is mapped too
  datal = data[rep(1:nrow(data),nrow(id.group)),,drop=FALSE]
  datal[,groupvar] = factor(rep(levels(data[,groupvar]),each=nrow(data)),levels=levels(data[,groupvar]))
  Xl = model.matrix(model[-2], data = datal)
  groupw = lapply(id.target$id,function(x){
    levels(datal[,groupvar])[which(sapply(split(Xl[,x]!=0,datal[,groupvar]),any))]
  })
  if (any(sapply(groupw,length)!=1))
    stop("each target parameter in 'which' must correspond to a single non-reference group")
  id.target$group = unlist(groupw)
  id.target = id.target[order(match(id.target$group, id.group$id)),]
  id.target$pos = 1:n.target
  list(id.target = id.target, n.target = n.target)
}

#' @noRd
batss.trial.posterior = function(inf,fit,delta){
  prob = INLA::inla.pmarginal(delta, fit$marginals.fixed[[unlist(inf[1])]])
  ifelse(inf[2]=="greater",1-prob,prob)
}
