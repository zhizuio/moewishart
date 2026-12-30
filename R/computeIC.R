#' @title Information criteria for Wishart mixtures and MoE models
#'
#' @description
#' Compute AIC, BIC, and ICL for EM fits; and a posterior-mean plug-in
#' ICL and AIC approximations together with PSIS-LOO expected log predictive density
#' for Bayesian fits. Supports \code{mixturewishart} and \code{moewishart}.
#'
#' @name computeIC
#' @importFrom utils tail
#' @importFrom loo loo
#'
#' @param fit A fitted object returned by \code{mixturewishart()} or
#'   \code{moewishart()}.
#' @param S_list Original list of SPD observation matrices. Required for
#'   Bayesian plug-in ICL; not needed for EM.
#' @param X Original gating covariate matrix (including intercept if used).
#'   Required for Bayesian MoE plug-in ICL; not needed otherwise.
#' @param estimate_nu Logical indicating whether component degrees of freedom
#'   were estimated. If NULL, uses \code{fit$estimate_nu}. Supply explicitly
#'   for older fitted objects that do not store this field.
#'
#' @details
#' For EM fits, AIC and BIC use the final observed-data log likelihood
#' and the number \eqn{d} of free parameters:
#' \deqn{\mathrm{AIC}=2d-2\ell,\quad \mathrm{BIC}=d\log(n)-2\ell.}
#' The conventional BIC-scale classification approximation is
#' \deqn{\mathrm{ICL}=\mathrm{BIC}-2\sum_{i,k}\tau_{ik}\log\tau_{ik}.}
#' Here \eqn{\tau} is \code{fit$tau} for mixture EM or \code{fit$gamma}
#' for MoE EM. Zeros contribute zero to the entropy.
#'
#' Parameter counts are \eqn{d=(K-1)+Kp(p+1)/2+K I_\nu} for the
#' ordinary mixture and \eqn{d=q(K-1)+Kp(p+1)/2+K I_\nu} for MoE,
#' where \eqn{I_\nu} indicates whether degrees of freedom are estimated.
#'
#' For Bayesian fits, this function reports **plug-in approximations**,
#' not conventional MLE-based AIC or integrated complete-data ICL:
#' \deqn{\mathrm{AIC}_{plug}=2d-2\ell(\bar\theta).}
#' \deqn{\mathrm{ICL}_{plug}= -2\ell(\bar\theta)+d\log n
#' -2\sum_{i,k}\tau_{ik}(\bar\theta)\log\tau_{ik}(\bar\theta).}
#' The posterior means \eqn{\bar\theta} are formed after ordering
#' components by increasing degrees of freedom at each retained draw.
#' MoE gating coefficients are rebased so that the last ordered component
#' is the reference. This relabeling convention may be unreliable if
#' component degrees of freedom overlap substantially.
#'
#' Bayesian PSIS-LOO is calculated separately from
#' \code{fit$loglik_individual}, assumed to contain one row per original
#' MCMC iteration. Burn-in is removed and thinning is applied to those rows.
#' Inspect Pareto-k diagnostics before interpreting PSIS-LOO.
#'
#' @return For EM, a list containing \code{AIC}, \code{BIC}, \code{ICL},
#'   \code{parameter_count}, and \code{ICL_type}. For Bayesian fits,
#'   a list containing \code{AIC_plugin}, \code{ICL} (plug-in), \code{BIC_plugin},
#'   \code{loglik_plugin}, \code{parameter_count}, \code{ICL_type},
#'   and \code{elpd} (a \code{loo} object).
#'
#' @examples
#' \dontrun{
#' set.seed(123)
#' n <- 200; p <- 2; K <- 3; Xq <- 3
#' betas <- matrix(runif(Xq * K, -2, 2), Xq, K)
#' betas[, K] <- 0
#' dat <- simData(n, p, Xq = Xq, K = K, betas = betas,
#'                pis = c(0.35, 0.40, 0.25), nus = c(8, 12, 3))
#' X <- cbind(1, dat$X)
#' fit <- moewishart(dat$S, X = X, K = K, niter = 1000, burnin = 300)
#' computeIC(fit, S_list = dat$S, X = X, estimate_nu = TRUE)
#' fit_em <- moewishart(dat$S, X = X, K = K, method = "em")
#' computeIC(fit_em, estimate_nu = TRUE)
#' }
#' @export

computeIC <- function(fit, S_list = NULL, X = NULL, estimate_nu = NULL) {
  is_mix_em <- inherits(fit, "mixturewishart.em")
  is_moe_em <- inherits(fit, "moewishart.em")
  is_mix_bayes <- inherits(fit, "mixturewishart.bayes")
  is_moe_bayes <- inherits(fit, "moewishart.bayes")
  if (sum(c(is_mix_em, is_moe_em, is_mix_bayes, is_moe_bayes)) != 1L)
    stop("Unrecognized or ambiguous fit class.")
  
  get_estimate_nu <- function() {
    flag <- if (!is.null(estimate_nu)) estimate_nu else fit$estimate_nu
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag))
      stop("Supply estimate_nu=TRUE/FALSE or store fit$estimate_nu.")
    as.integer(flag)
  }
  entropy <- function(tau) {
    if (!is.matrix(tau) || any(!is.finite(tau)) || any(tau < 0))
      stop("Invalid classification probabilities.")
    -sum(ifelse(tau > 0, tau * log(pmax(tau, .Machine$double.xmin)), 0))
  }
  logsumexp_rows <- function(A) {
    mx <- apply(A, 1L, max)
    if (any(!is.finite(mx))) stop("Nonfinite component log densities.")
    mx + log(rowSums(exp(A - mx)))
  }
  softmax <- function(eta) {
    mx <- apply(eta, 1L, max)
    W <- exp(eta - mx)
    W / rowSums(W)
  }
  
  if (is_mix_em || is_moe_em) {
    tau <- if (is_mix_em) fit$tau else fit$gamma
    if (!is.matrix(tau)) stop("EM fit lacks responsibilities.")
    n <- nrow(tau); K <- ncol(tau)
    p <- nrow(fit$Sigma[[1L]])
    q <- if (is_moe_em) nrow(fit$Beta) else 0L
    d <- if (is_mix_em) (K - 1L) else q * (K - 1L)
    d <- d + K * p * (p + 1) / 2 + K * get_estimate_nu()
    ll <- tail(fit$loglik, 1L)
    if (length(ll) != 1L || !is.finite(ll)) stop("Invalid final EM loglik.")
    BIC <- d * log(n) - 2 * ll
    return(list(AIC = 2 * d - 2 * ll, BIC = BIC,
                ICL = BIC + 2 * entropy(tau),
                parameter_count = d, ICL_type = "EM-BIC"))
  }
  
  # Bayesian: full data are needed to evaluate the likelihood at posterior means.
  if (is.null(S_list) || !is.list(S_list) || !length(S_list))
    stop("Bayesian plug-in ICL requires S_list (original SPD matrices).")
  n <- length(S_list)
  p <- nrow(S_list[[1L]])
  if (is.null(p) || p < 1L) stop("Invalid S_list.")
  for (S in S_list) {
    if (!is.matrix(S) || !identical(dim(S), c(p, p)) ||
        any(!is.finite(S)) || is.null(tryCatch(chol(S), error = function(e) NULL)))
      stop("S_list must contain finite SPD matrices of common dimension.")
  }
  nu_all <- fit$nu
  if (!is.matrix(nu_all)) stop("Bayesian fit$nu must be draws x K matrix.")
  K <- ncol(nu_all)
  burnin <- fit$burnin; niter <- fit$niter; thin <- fit$thin
  if (length(burnin) != 1L || length(niter) != 1L || length(thin) != 1L ||
      any(!is.finite(c(burnin, niter, thin))) || burnin < 0 ||
      niter <= burnin || thin < 1 || thin != as.integer(thin))
    stop("Invalid burnin/niter/thin metadata.")
  saved_iterations <- seq.int(thin, niter, by = thin)
  if (nrow(nu_all) != length(saved_iterations))
    stop("fit$nu rows do not match saved iterations; check storage convention.")
  rows <- which(saved_iterations > burnin)
  if (length(rows) < 2L) stop("Too few post-burn-in saved draws.")
  if (length(fit$Sigma) != nrow(nu_all)) stop("Sigma draw count mismatch.")
  
  if (is_moe_bayes) {
    if (is.null(X) || !is.matrix(X) || nrow(X) != n || any(!is.finite(X)))
      stop("Bayesian MoE plug-in ICL requires numeric n x q X, including intercept.")
    q <- ncol(X)
    beta_draws <- fit$Beta_samples
    if (!isTRUE(all(dim(beta_draws) == c(nrow(nu_all), q, K))))
      stop("Unexpected Beta_samples dimensions.")
  } else {
    q <- 0L
    if (!is.matrix(fit$pi) || !isTRUE(all(dim(fit$pi) == dim(nu_all))))
      stop("Bayesian mixture requires fit$pi with dimensions draws x K.")
  }
  
  # Align labels by ascending nu for every draw, then average parameters.
  # This is a deterministic identification convention, not a guarantee
  # against overlapping component degrees of freedom.
  m <- length(rows)
  nu_mean <- numeric(K)
  Sigma_mean <- array(0, c(p, p, K))
  if (is_mix_bayes) pi_mean <- numeric(K)
  if (is_moe_bayes) Beta_mean <- matrix(0, q, K)
  for (r in rows) {
    ord <- order(nu_all[r, ])
    nu_mean <- nu_mean + nu_all[r, ord] / m
    Sd <- fit$Sigma[[r]]
    if (!isTRUE(all(dim(Sd) == c(p, p, K)))) stop("Invalid Sigma draw shape.")
    Sigma_mean <- Sigma_mean + Sd[, , ord, drop = FALSE] / m
    if (is_mix_bayes) {
      pi_mean <- pi_mean + fit$pi[r, ord] / m
    } else {
      B <- matrix(beta_draws[r, , ], nrow = q, ncol = K)[, ord, drop = FALSE]
      B <- sweep(B, 1L, B[, K], FUN = "-") # reference is sorted component K
      Beta_mean <- Beta_mean + B / m
    }
  }
  
  if (is_mix_bayes) {
    if (any(pi_mean <= 0) || any(!is.finite(pi_mean)))
      stop("Invalid posterior mean mixture probabilities.")
    prior_log_weights <- matrix(rep(log(pi_mean / sum(pi_mean)), each = n), n, K)
  } else {
    prior_log_weights <- log(pmax(softmax(X %*% Beta_mean), .Machine$double.xmin))
  }
  
  # Exact Wishart log-density at the plug-in posterior means.
  logdetS <- vapply(S_list, function(S) {
    R <- chol(S); 2 * sum(log(diag(R)))
  }, numeric(1))
  S_mat <- t(vapply(S_list, as.vector, numeric(p * p)))
  log_comp <- matrix(NA_real_, n, K)
  for (k in seq_len(K)) {
    R <- chol(Sigma_mean[, , k])
    logdetSig <- 2 * sum(log(diag(R)))
    tr <- drop(S_mat %*% as.vector(chol2inv(R)))
    nu <- nu_mean[k]
    if (!is.finite(nu) || nu <= p - 1) stop("Invalid posterior mean nu.")
    log_comp[, k] <- prior_log_weights[, k] +
      (nu - p - 1) * logdetS / 2 - tr / 2 -
      nu * p * log(2) / 2 - nu * logdetSig / 2 -
      moewishart::lmvgamma(nu / 2, p)
  }
  pointwise <- logsumexp_rows(log_comp)
  ll_plugin <- sum(pointwise)
  tau_plugin <- exp(log_comp - pointwise)
  d <- if (is_mix_bayes) K - 1L else q * (K - 1L)
  d <- d + K * p * (p + 1) / 2 + K * get_estimate_nu()
  aic_plugin <- 2 * d - 2 * ll_plugin
  bic_plugin <- d * log(n) - 2 * ll_plugin
  icl_plugin <- bic_plugin + 2 * entropy(tau_plugin)
  
  # PSIS-LOO uses per-observation log likelihood at saved MCMC states.
  # The current samplers store all iterations in loglik_individual.
  log_lik_all <- fit$loglik_individual
  if (!is.matrix(log_lik_all) || !isTRUE(all(dim(log_lik_all) == c(niter, n))))
    stop("Expected fit$loglik_individual as niter x n matrix.")
  keep <- seq.int(burnin + 1L, niter, by = thin)
  log_lik <- log_lik_all[keep, , drop = FALSE]
  if (any(!is.finite(log_lik))) stop("Nonfinite pointwise log likelihood.")
  
  loo_result <- loo::loo(log_lik)
  
  list(ICL = icl_plugin, 
       AIC_plugin = aic_plugin, 
       BIC_plugin = bic_plugin,
       loglik_plugin = ll_plugin, 
       parameter_count = d,
       ICL_type = "Bayesian posterior-mean plug-in ICL",
       elpd = loo_result)
}
