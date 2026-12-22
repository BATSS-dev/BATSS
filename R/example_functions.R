# ----- ALLOCATION -----

#' @name alloc.simple
#' @title Simple allocation function
#' @description [alloc.simple] independently randomises each unit to a group (i.e., flips a coin for each unit) so that the observed allocation probabilities may be far from the target ones. This strategy is often considered to be a poor choice.
#' @param m the 'BATSS' ingredient '`m`', a scalar corresponding to the number of participants to be allocated.
#' @param prob the 'BATSS' ingredient '`prob`', a named vector of allocation ratios or probabilities.
#' @return [alloc.simple] returns an object of class \link[base]{factor} of length '`m`' with levels matching the names of the vector '`prob`'.
#' @seealso [alloc.balanced()], another group allocation function.
#' @examples
#' alloc.simple(100, prob = c(A=.4,B=.6))
#' table(alloc.simple(100, prob = c(A=.4,B=.6)))
#' table(alloc.simple(100, prob = c(A=.4,B=.6)))
#' @export
alloc.simple = function(m,prob){
  prob = abs(prob)/sum(abs(prob)) # normalise probabilities
  factor(sample(names(prob), m, replace=TRUE, prob = prob), levels=names(prob))
}

#' @name alloc.balanced
#' @title Balanced allocation function
#' @description [alloc.balanced] first allocates the largest possible number of units to the different groups given their exact target probabilities and then assigns randomly the remaining units to the different groups according to multinomial draws. This method leads to observed allocation probabilities matching the target ones when m*prob is an integer for each group and to observed allocation probabilities (on average) closer to the target ones compared to [alloc.simple].
#' @param m the 'BATSS' ingredient '`m`', a scalar corresponding to the number of participants to be allocated.
#' @param prob the 'BATSS' ingredient '`prob`', a named vector of allocation ratios or probabilities.
#' @return [alloc.balanced] returns an object of class \link[base]{factor} of length '`m`' with levels matching the names of the vector '`prob`'.
#' @seealso [alloc.simple()], another group allocation function.
#' @examples
#' alloc.balanced(100, prob = c(A=.4,B=.6))
#' table(alloc.balanced(100, prob = c(A=.4,B=.6)))
#' table(alloc.balanced(100, prob = c(A=.4,B=.6)))
#' @export
alloc.balanced = function(m,prob){
  prob = abs(prob)/sum(abs(prob))
  m0.g = floor(prob*m)
  m0   = sum(m0.g)
  factor(rep(names(prob),m0.g+rmultinom(1,m-m0,prob)),
         levels=names(prob))
}


# ----- EFFICACY, ARMS -----

#' @name eff.arm.simple
#' @title Simple arm efficacy stop 
#' @description allows stopping an arm for efficacy at a given look when the probability of the corresponding target parameter being greater or smaller (depending on the argument `'alternative'` of [batss.glm]) than `delta.eff` is greater than a fixed value `b`.
#' @param posterior the 'BATSS' ingredient '`posterior`' corresponding, in this context, to the (posterior) probability of the target parameter being greater or smaller (depending on the argument `'alternative'` of [batss.glm]) than '`delta.eff`'.
#' @param b the cut-off value used to declare efficacy (to be defined in `eff.arm.control`).
#' @return [eff.arm.simple] returns a logical constant.
#' @export
eff.arm.simple = function(posterior,b){
  posterior > b
}

#' @name eff.arm.infofract
#' @title information-fraction based arm efficacy stop 
#' @description allows stopping an arm for efficacy at a given look when the probability of the corresponding target parameter being greater or smaller (depending on the argument `'alternative'` of [batss.glm]) than `delta.eff` is greater than a function of the information fraction at that look.
#' @param posterior the 'BATSS' ingredient '`posterior`' corresponding, in this context, to the (posterior) probability of the target parameter being greater or smaller (depending on the argument `'alternative'` of [batss.glm]) than '`delta.eff`'.
#' @param b a tuning parameter (to be defined in `eff.arm.control`).
#' @param n the 'BATSS' ingredient '`n`' corresponding to the vector of number of recruited participants per arm including the control group.
#' @param N the 'BATSS' ingredient '`N' corresponding to the maximum (planned) sample size.
#' @param p a tuning parameter (to be defined in `eff.arm.control`).
#' @return [eff.arm.infofract] returns a logical constant.
#' @export
eff.arm.infofract = function(posterior,b,n,N,p){
  posterior > (1-(b*(sum(n)/N)^p))
}


# ----- EFFICACY, TRIAL -----

#' @name eff.trial.all
#' @title trial efficacy stop 
#' @description allows stopping the trial for efficacy if *all* target parameters reached efficacy at the look of interest or before.
#' @param eff.target the 'BATSS' ingredient '`eff.target`' corresponding to a \link[base]{logical} vector of the same length as argument `which` (i.e., the number of target parameters) indicating if efficacy was reached for each target parameter at that stage or at a previous stage.
#' @return [eff.trial.all] returns a logical constant.
#' @export
eff.trial.all = function(eff.target){all(eff.target)}

#' @name eff.trial.any
#' @title trial efficacy stop 
#' @description allows stopping the trial for efficacy if *at least one* target parameter reached efficacy at the look of interest.
#' @param eff.target the 'BATSS' ingredient '`eff.target`' corresponding to a \link[base]{logical} vector of the same length as argument `which` (i.e., the number of target parameters) indicating if efficacy was reached for each target parameter at that stage or at a previous stage.
#' @return [eff.trial.any] returns a logical constant.
#' @export
eff.trial.any = function(eff.target){any(eff.target)}


# ----- FUTILITY, ARMS -----

#' @name fut.arm.simple
#' @title arm futility stop 
#' @description allows stopping an arm for futility when the probability of the corresponding target parameter being greater or smaller (depending on the argument `'alternative'` of [batss.glm]) than '`delta.fut`' is smaller than a fixed value '`b`'
#' @param posterior the 'BATSS' ingredient '`posterior`' corresponding, in this context, to the (posterior) probability of the target parameter being greater or smaller (depending on the argument `'alternative'` of [batss.glm]) than '`delta.fut`'.
#' @param b the cut-off value used to declare futility (to be defined in `fut.arm.control`).
#' @return [fut.arm.simple] returns a logical constant.
#' @export
fut.arm.simple = function(posterior,b){
  posterior < b
}


# ----- FUTILITY, TRIAL -----

#' @name fut.trial.all
#' @title trial futility stop 
#' @description allows stopping the trial for futility if *all* target parameters reached futility at the look of interest or before.
#' @param fut.target the 'BATSS' ingredient '`fut.target`' corresponding to a \link[base]{logical} vector of the same length as argument `which` (i.e., the number of target parameters) indicating if futility was declared for each target parameter at that stage or at a previous stage.
#' @return [fut.trial.all] returns a logical constant.
#' @export
fut.trial.all = function(fut.target){all(fut.target)}


# ----- RAR -----

#' @name RAR.trippa
#' @title RAR of Trippa et al. (2012)
#' @description define the group allocation probabilities based on the response adaptive randomisation rule of Trippa et al. (2012)
#' @param posterior the 'BATSS' ingredient '`posterior`' corresponding, in this context, to the (posterior) probability of the active target parameters being greater or smaller (depending on the argument `'alternative'` of [batss.glm]) than '`delta.RAR`'.
#' @param n the 'BATSS' ingredient '`n`' corresponding to the vector of number of recruited participants per arm including the control group at the look of interest.
#' @param N the 'BATSS' ingredient '`N' corresponding to the maximum (planned) sample size.
#' @param ref the 'BATSS' ingredient '`ref`' corresponding to a \link[base]{logical} vector of the same length and order as `'prob0'` (i.e., number of arms initially included in the study including the reference group)) and indicating which group is the reference one.
#' @param active the 'BATSS' ingredient '`active`' corresponding to a \link[base]{logical} vector of the same length and order as `'prob0'` (i.e., number of arms initially included in the study including the reference group)) and  indicating if each arm is active at the look of interest.
#' @param gamma a scaling factor (to be defined in `RAR.arm.control`).
#' @param eta a scaling factor (to be defined in `RAR.arm.control`).
#' @param nu a scaling factor (to be defined in `RAR.arm.control`).
#' @return [RAR.trippa] returns a vector of probabilities with length of active.
#' @export
RAR.trippa = function(posterior,n,N,ref,active,gamma,eta,nu){
  g = sum(active)
  h = gamma*(sum(n)/N)^eta
  prob = rep(NA,g)

  # reference (exp(nu*d) only where exp(d)^nu would overflow)
  d = max(n[!ref])-n[ref]
  prob[1] = (if (d < 710) {exp(d)^nu} else {exp(nu*d)})/(g-1)
  # targets (equal split if all active posteriors are 0)
  if (sum(posterior^h) > 0) {
    prob[2:g] = (posterior^h)/(sum(posterior^h))
  } else {
    prob[2:g] = 1/(g-1)
  }
  #
  prob
}

#' @name RAR.optimal
#' @title 'Optimal' control allocation
#' @description technically not response adaptive but keeps allocation ratio to control at the square root of active intervention arms
#' @param active the 'BATSS' ingredient '`active`' corresponding to a \link[base]{logical} vector of the same length and order as `'prob0'` (i.e., number of arms initially included in the study including the reference group)) and  indicating if each arm is active at the look of interest.
#' @return [RAR.optimal] returns a vector of probabilities with length of active.
#' @export
RAR.optimal = function(active){
  K    = sum(active)-1
  tot  = K+sqrt(K)
  prob = c(sqrt(K), rep(1,K))/tot
  prob
}


# ----- ORDINAL OUTCOME -----

# category probabilities after shifting baseline proportions 'props' by the linear predictor 'eta'
# (cumulative model: F^-1(P(Y<=k)) = F^-1(cumsum(props)[k]) - eta, with F the logistic or normal cdf)
apply_logOR = function(props, eta, cdf="logit"){
  if(cdf=="probit"){
    qfun = qnorm
    pfun = pnorm
  }else{
    qfun = qlogis
    pfun = plogis
  }
  cprops  = cumsum(props)
  cprops1 = pfun(qfun(cprops[-length(cprops)]) - eta)
  c(cprops1[1], diff(cprops1), 1-cprops1[length(cprops1)])
}

#' @name rpom
#' @title Ordinal outcome generation under a proportional odds model
#' @description [rpom] generates ordinal outcomes with categories `1, ..., length(props)` under a proportional odds model with logit link (default), i.e. with \eqn{logit P(Y \le k) = \alpha_k - \eta}, or under the corresponding cumulative probit model, i.e. with \eqn{\Phi^{-1}(P(Y \le k)) = \alpha_k - \eta}, where the cut-points (e.g., \eqn{\alpha_k = logit(p_1+...+p_k)} for the logit link) are defined by the baseline category proportions `props` and \eqn{\eta} is the linear predictor (in the absence of an intercept and additional predictors, the log odds ratio with respect to baseline). Positive values of `eta` thus shift the outcome towards higher categories, matching the parametrisation of the INLA family `pom` (and of \link[MASS]{polr}). It is meant to be used as the outcome generating function in argument `var` of [batss.glm] together with `family = "pom"` and `link = "identity"`, in which case [batss.glm] passes the linear predictor to `eta` and fits the model with the same `cdf` (provided via '`var.control`', e.g., `var.control = list(y = list(props = rep(0.1, 10), cdf = "probit"))`).
#' @param n the number of observations to generate.
#' @param props a vector of baseline category probabilities (summing to 1), to be provided via '`var.control`' in [batss.glm]. INLA's `pom` family accepts at most 10 categories.
#' @param eta a vector of length `n` (or a scalar, then used for all `n` observations) of linear predictor values.
#' @param cdf a character string, either `"logit"` (default; proportional odds model) or `"probit"` (cumulative probit model), corresponding to the options of `control.pom` of the INLA family `pom`.
#' @return [rpom] returns an integer vector of length `n` with values in `1, ..., length(props)`.
#' @seealso [batss.glm()]
#' @examples
#' table(rpom(1000, props = rep(0.1, 10), eta = 0))
#' table(rpom(1000, props = rep(0.1, 10), eta = 0.4))
#' table(rpom(1000, props = rep(0.1, 10), eta = 0.25, cdf = "probit"))
#' @export
rpom = function(n, props, eta, cdf="logit"){
  if(!is.element(cdf, c("logit","probit"))){stop("'cdf' should be 'logit' or 'probit'")}
  if(length(eta)==1){eta = rep(eta, n)}
  probs_list = lapply(unique(eta), function(x){apply_logOR(props, x, cdf)})
  names(probs_list) = unique(eta)
  vapply(eta, FUN.VALUE = integer(1),
         function(etaw){sample(seq_along(props), size = 1, prob = probs_list[[as.character(etaw)]])})
}
