#' Multiscale MOSUM algorithm with localised pruning for multivariate data
#'
#' Multiscale multivariate MOSUM procedure with (possibly) asymmetric bandwidths
#' and localised pruning based on Schwarz criterion.
#' @param x input data, a \code{numeric} matrix (or an object coercible to one
#' with \code{as.matrix}, such as a \code{data.frame} or a multivariate \code{ts} object)
#' with \code{n} rows (time points) and \code{p} columns (variables)
#' @param G a vector of bandwidths, given as either integers less than \code{n/2},
#' or numbers between \code{0} and \code{0.5} describing the moving sum bandwidths relative to \code{n}.
#' Asymmetric bandwidths obtained as the Cartesian product of the set \code{G} with itself are used for change point analysis.
#' Alternatively, an object of class \code{multiscale.grid} (see \code{mosum:::multiscale.grid})
#' @param max.unbalance a numeric value for the maximal ratio between maximal and minimal bandwidths to be used for candidate generation,
#' \code{1 <= max.unbalance <= Inf}
#' @param var.est.method how the (local) covariance matrix in the weight matrix is estimated for candidate generation;
#' possible values are \code{"mosum.diagonal"}, \code{"mosum.full"} and \code{"custom"}
#' (see \link[mosum]{mosum.mv}), and \code{"all"}, for which candidates are generated with
#' both \code{"mosum.diagonal"} and \code{"mosum.full"}.
#' By default (\code{var.est.method = NULL}), \code{"all"} is used when \code{p <= 3} and
#' \code{"mosum.diagonal"} when \code{p >= 4}, as recommended in Section 3.2 of the reference:
#' estimating the full covariance matrix locally becomes numerically unstable and computationally costly
#' as the dimension increases
#' @param var.custom a symmetric, positive definite \code{p x p} matrix;
#' use iff \code{var.est.method = "custom"}
#' @param boundary.extension a logical value indicating whether the boundary
#' values should be filled-up with CUSUM values
#' @param threshold string indicating which threshold should be used to determine significance,
#' see \link[mosum]{mosum.mv}; alternatively (\code{threshold = "custom"}),
#' it is possible to parse a user-defined function with \code{threshold.function}
#' @param alpha a numeric value for the significance level with \code{0 < alpha < 1}
#' @param threshold.function function object of form \code{function(G_l, G_r, n, alpha)}, to compute a
#' threshold of significance for different bandwidths \code{(G_l, G_r)}; use iff \code{threshold = "custom"}
#' @param criterion how to determine whether an exceeding point is a change point; to be parsed to \link[mosum]{mosum.mv}
#' @param eta,epsilon see \link[mosum]{mosum.mv}
#' @param cov.method string specifying how the data is standardised for the evaluation of the Schwarz criterion
#' in each local environment, i.e. the choice of the standardization matrix. The covariance is estimated from the data in the local environment
#' after centering each segment (as given by the change point candidates).
#' Possible values are
#' \itemize{
#'    \item{\code{"Ledoit-Wolf"}}{(default) linear shrinkage estimator which shrinks the sample covariance matrix
#'    towards its diagonal with data-driven weights (Ledoit and Wolf, 2004); recommended in Section 4 of the reference
#'    as a numerically stable choice across dimensions}
#'    \item{\code{"switch"}}{sample covariance matrix; if it is (close to) singular,
#'    the diagonal of the sample covariance matrix is used instead}
#'    \item{\code{"manual.centering"}}{sample covariance matrix; an error is raised if it is (close to) singular}
#'    \item{\code{"manual.centering.diag"}}{diagonal of the sample covariance matrix}
#'    \item{\code{"Ledoit-Wolf_identity"}}{Ledoit-Wolf shrinkage estimator with identity target}
#'    \item{\code{"Ledoit-Wolf_spherical"}}{Ledoit-Wolf shrinkage estimator with spherical (scaled identity) target}
#'    \item{\code{"identity"}}{no standardisation}
#'    \item{\code{"custom"}}{a fixed covariance matrix parsed with \code{BIC.matrix}}
#' }
#' For univariate data (\code{p = 1}), the standardisation does not affect the outcome and is skipped
#' @param BIC.matrix a symmetric, positive definite \code{p x p} matrix; use iff \code{cov.method = "custom"}
#' @param rule string for the choice of sorting criterion for change point candidates in merging step.
#' Possible values are:
#' \itemize{
#' \item{\code{"jump"}}{largest (rescaled) jump size; ties are broken by the shortest detection interval}
#' \item{\code{"pval"}}{smallest (approximate) p-value}
#' }
#' @param penalty string specifying the type of penalty term to be used in Schwarz criterion; possible values are:
#' \itemize{
#' \item{\code{"log"}}{use \code{penalty = log(n)^pen.exp}}
#' \item{\code{"polynomial"}}{use \code{penalty = n^pen.exp}}
#' }
#' @param pen.exp exponent for the penalty term (see \code{penalty})
#' @return S3 object of class \code{multiscale.mv.cpts}, which contains the following fields:
#'    \item{x}{input data (as an \code{n x p} matrix)}
#'    \item{time}{time stamps of the input data (\code{time(x)} for \code{ts} objects, \code{1:n} otherwise)}
#'    \item{cpts}{estimated change points}
#'    \item{cpts.info}{data frame containing information about estimated change points}
#'    \item{pooled.cpts}{set of change point candidates that have been considered by the algorithm}
#'    \item{G}{bandwidths}
#'    \item{var.est.method, threshold, alpha, threshold.function}{input parameters}
#'    \item{criterion, eta, epsilon}{input parameters}
#'    \item{cov.method, rule, penalty, pen.exp}{input parameters}
#' @details Change point candidates are generated by \link[mosum]{mosum.mv} with all bandwidths in the grid,
#' and then pruned by localised exhaustive search minimising the Schwarz criterion.
#' The default bandwidths are given by \code{bandwidths.default(n, p = p)}, i.e. a Fibonacci sequence starting from
#' \code{G_min = max(10, p)} and bounded by \code{G_max = min(n/2, n^(2/3))}, see \link[mosum]{bandwidths.default} and Section 3.3 of the reference.
#' For univariate data, see \link[mosum]{multiscale.localPrune}.
#' @references H. Cho, C. Kirch and N. Stoffregen (2026)
#' Multivariate data segmentation via multiscale moving sum procedures with localized pruning.
#' @references H. Cho and C. Kirch (2022) Two-stage data segmentation permitting multiscale change points, heavy tails and dependence.
#' \emph{Annals of the Institute of Statistical Mathematics}, Volume 74, Number 4, pp. 653-684.
#' @examples
#' set.seed(123)
#' n <- 1000; p <- 5
#' mu <- matrix(0, n, p)
#' mu[201:400, 1:2] <- 1
#' mu[401:430, 3:5] <- -2
#' mu[431:1000, 4] <- 1
#' x <- mu + matrix(rnorm(n * p), n, p)
#' mlp <- multiscale.localPrune.mv(x)
#' print(mlp)
#' summary(mlp)
#' plot(mlp)
#' @seealso \link[mosum]{mosum.mv}
#' @importFrom methods is
#' @export
multiscale.localPrune.mv <- function(x, G = NULL, max.unbalance = 4,
                                     var.est.method = NULL,
                                     var.custom = NULL, boundary.extension = TRUE,
                                     threshold = c('LHD-AP', 'HD-AP', 'FD-EX', 'custom'),
                                     alpha = .05, threshold.function = NULL,
                                     criterion = c('eta', 'epsilon'), eta = 0.4, epsilon = 0.2,
                                     cov.method = c('Ledoit-Wolf', 'switch', 'manual.centering', 'manual.centering.diag',
                                                    'Ledoit-Wolf_identity', 'Ledoit-Wolf_spherical',
                                                    'identity', 'custom'),
                                     BIC.matrix = NULL,
                                     rule = c('jump', 'pval'), penalty = c('log', 'polynomial'), pen.exp = 1.01) {

  threshold <- match.arg(threshold)
  criterion <- match.arg(criterion)
  cov.method <- match.arg(cov.method)
  rule <- match.arg(rule)
  penalty <- match.arg(penalty)

  x.input <- mv.input(x)
  xt <- t(x.input)
  n <- ncol(xt)
  p <- nrow(xt)

  if (is.null(var.est.method)) {
    var.est.method <- if (p <= 3) 'all' else 'mosum.diagonal'
  } else {
    var.est.method <- match.arg(var.est.method, c('mosum.diagonal', 'mosum.full', 'all', 'custom'))
  }
  if (is.null(G)) G <- bandwidths.default(n, p = p)
  if (is(G, 'integer') || is(G, 'numeric')) {
    grid <- multiscale.grid(G, max.unbalance = max.unbalance)
  } else if (is(G, 'multiscale.grid')) {
    grid <- G
  } else stop('Expecting a vector of numbers')
  abs.bandwidth <- all(grid$grid >= 1)

  stopifnot(max.unbalance >= 1)
  stopifnot((criterion == 'eta' & eta <= 1 & eta > 0) || (criterion == 'epsilon' & epsilon <= 1 & epsilon > 0))
  log.penalty <- (penalty == 'log')
  if (threshold == 'custom' && is.null(threshold.function)) stop('Supply the custom threshold function')
  if (cov.method == 'custom' && is.null(BIC.matrix)) stop('Supply BIC.matrix for cov.method = custom')

  var.methods <- if (var.est.method == 'all') c('mosum.diagonal', 'mosum.full') else var.est.method
  if (p == 1) var.methods <- unique(sub('mosum.full', 'mosum.diagonal', var.methods)) # identical for p = 1
  if (('mosum.full' %in% var.methods) && p > 5) {
    warning('Using mosum.full with dimension p > 5 may be computationally unstable or slow.')
  }

  all.cpts0 <- matrix(NA, ncol = 6, nrow = 0)
  for (i in seq_len(nrow(grid$grid))) {
    G1 <- grid$grid[[i, 1]]
    G2 <- grid$grid[[i, 2]]
    for (vm in var.methods) {
      if (threshold == 'custom') {
        m <- mosum.mv.help(xt, G = G1, G.right = G2, var.est.method = vm,
                           var.custom = var.custom, boundary.extension = boundary.extension,
                           threshold = 'custom', threshold.custom = threshold.function(G1, G2, n, alpha),
                           alpha = alpha, criterion = criterion, eta = eta, epsilon = epsilon)
      } else {
        m <- mosum.mv.help(xt, G = G1, G.right = G2, var.est.method = vm,
                           var.custom = var.custom, boundary.extension = boundary.extension,
                           threshold = threshold, alpha = alpha,
                           criterion = criterion, eta = eta, epsilon = epsilon)
      }
      if (length(m$cpts) > 0) {
        G1a <- m$G.left
        G2a <- m$G.right
        all.cpts0 <- rbind(all.cpts0,
                           cbind(m$cpts, G1a, G2a, G1a + G2a,
                                 mosum.mv.pValue(m$stat[m$cpts], n, G1a, G2a, p),
                                 m$stat[m$cpts] * sqrt(G1a + G2a) / sqrt(G1a * G2a)))
      }
    }
  }

  all.cpts0 <- all.cpts0[sort(all.cpts0[, 1], decreasing = FALSE, index.return = TRUE)$ix, , drop = FALSE]
  all.cpts <- dup.merge(all.cpts0) # if there are duplicates, only select one
  ac <- nrow(all.cpts)
  if (ac > 0) {
    lp <- local.prune.mv(xt, all.cpts, rule, log.penalty, pen.exp, cov.method, BIC.matrix)
    est.cpts <- lp$est.cpts
    est.cpts.ind <- detect.interval(all.cpts0, est.cpts)
  } else {
    est.cpts.ind <- est.cpts <- integer(0)
  }

  est.cpts.info <- data.frame(cpts = all.cpts0[est.cpts.ind, 1],
                              G.left = all.cpts0[est.cpts.ind, 2],
                              G.right = all.cpts0[est.cpts.ind, 3],
                              p.value = all.cpts0[est.cpts.ind, 5],
                              jump = all.cpts0[est.cpts.ind, 6])
  if (!abs.bandwidth) G <- floor(n * sort(unique(c(grid$grid))))

  structure(list(x = x.input,
                 time = mv.time(x),
                 cpts = est.cpts,
                 cpts.info = est.cpts.info,
                 pooled.cpts = all.cpts[, 1],
                 G = G,
                 var.est.method = var.methods,
                 threshold = threshold,
                 alpha = alpha,
                 threshold.function = threshold.function,
                 criterion = criterion,
                 eta = eta,
                 epsilon = epsilon,
                 cov.method = cov.method,
                 rule = rule,
                 penalty = penalty,
                 pen.exp = pen.exp),
            class = 'multiscale.mv.cpts')
}

#' Localised pruning algorithm for multivariate data
#'
#' @param xt data as (p x n) matrix
#' @param all.cpts matrix of change point candidates, see \link[mosum]{multiscale.localPrune.mv}
#' @param max.cand maximal number of conflicting candidates for which exhaustive search is performed;
#' larger sets of candidates are thinned manually (as in \code{mosum:::local.prune})
#' @noRd
local.prune.mv <- function(xt, all.cpts, rule, log.penalty, pen.exp, cov.method, BIC.matrix,
                           max.cand = 24) {

  n <- ncol(xt)
  ac <- nrow(all.cpts)

  all.cpts <- cbind(all.cpts, 1:ac)
  cand_used <- rep(FALSE, ac)
  all.unique.cpts <- c(0, all.cpts[, 1], n)
  auc <- length(all.unique.cpts) - 2
  segments <- cbind(all.unique.cpts[1:(auc + 1)] + 1, all.unique.cpts[2:(auc + 2)]) # k_i + 1 | k_{i+1}

  current <- pool <- seq_len(ac)
  # sort candidates; ties are broken by the shortest detection interval
  rule.seq <- switch(rule,
                     'pval' = order(all.cpts[, 5], all.cpts[, 4], all.cpts[, 2], all.cpts[, 3]),
                     'jump' = order(-all.cpts[, 6], all.cpts[, 4], all.cpts[, 2], all.cpts[, 3]))
  est.cpts.ind <- est.cpts <- integer(0)
  # current = C, pool = P, est.cpts.ind = B (index)
  while (length(pool) > 0) {
    # step 1
    j <- rule.seq[1]
    current <- sort(current)

    # step 2
    le <- local.env(j, est.cpts.ind, all.cpts, current, ac)
    li <- le$li; li_final <- le$li_final
    ri <- le$ri; ri_final <- le$ri_final

    # step 3
    cand.ind <- ((li + 1):(ri - 1))[is.element((li + 1):(ri - 1), pool)]
    cand <- all.cpts[cand.ind, 1] # = D

    ind_middl_tmp <- segments[(li + 1):(ri - 1), 2]
    ind_middl_tmp <- ind_middl_tmp[which(!cand_used[(li + 1):(ri - 1)])]
    ind_tmp <- c(segments[li + 1, 1] - 1, ind_middl_tmp, segments[ri, 2])

    # standardise the data with the covariance estimated in the local environment
    x_tmp <- mv.standardise(cov.method, xt, ind_tmp, BIC.matrix)
    sub.sums <- extract_sub_mv(ind_tmp, x_tmp)

    doExhaustiveSearch <- TRUE
    # Too many candidates to do exhaustive search?
    if (length(cand) > max.cand) {
      # Count neighbourhood size of neighbours
      cand.rule.seq <- rule.seq[is.element(rule.seq, cand.ind)]
      cand_size <- rep(NA, length(cand))
      cand_size[1] <- length(cand)
      for (i_tmp in 2:length(cand)) {
        cand_size[i_tmp] <- mv.local.size(cand.rule.seq[i_tmp], est.cpts.ind, all.cpts, current, ac, pool)
      }
      if (any(cand_size <= max.cand)) {
        # Proceed with next candidate, for which exhaustive search IS possible
        rule_tmp <- cand.rule.seq[min(which(cand_size <= max.cand))]
        ind_star <- which(rule.seq == rule_tmp)
        rule.seq[ind_star] <- rule.seq[1]; rule.seq[1] <- rule_tmp
        doExhaustiveSearch <- FALSE
      } else {
        # Count neighbourhood size of remaining candidates
        cand_size <- rep(NA, length(rule.seq))
        cand_size[1] <- length(cand)
        for (i_tmp in seq(from = 2, length.out = length(rule.seq) - 1)) {
          cand_size[i_tmp] <- mv.local.size(rule.seq[i_tmp], est.cpts.ind, all.cpts, current, ac, pool)
        }
        if (any(cand_size <= max.cand)) {
          # Proceed with next candidate, for which exhaustive search IS possible
          ind_star <- min(which(cand_size <= max.cand))
          rule_tmp <- rule.seq[ind_star]; rule.seq[ind_star] <- rule.seq[1]; rule.seq[1] <- rule_tmp
          doExhaustiveSearch <- FALSE
        } else {
          # No more exhaustive search possible at all
          # --> merge the closest candidates manually, until exhaustive search becomes possible
          while (length(cand) > max.cand) {
            warning(paste0(length(cand), ' conflicting candidates, thinning manually'))
            k <- cand[which.min(diff(cand))]
            l <- which(sub.sums$table[, 2] == k)
            sub.sums$table[l + 1, 1] <- sub.sums$table[l, 1]
            sub.sums$table[l + 1, 3] <- sub.sums$table[l + 1, 3] + sub.sums$table[l, 3]
            sub.sums$vector[, l + 1] <- sub.sums$vector[, l + 1] + sub.sums$vector[, l]
            sub.sums$table <- sub.sums$table[-l, , drop = FALSE]
            sub.sums$vector <- sub.sums$vector[, -l, drop = FALSE]
            cand <- setdiff(cand, k)
            k.ind <- which(all.cpts[, 1] == k)
            cand.ind <- setdiff(cand.ind, k.ind); pool <- setdiff(pool, k.ind); rule.seq <- setdiff(rule.seq, k.ind)
            current <- setdiff(current, k.ind)
            cand_used[k.ind] <- TRUE
          }
        }
      }
    }

    if (doExhaustiveSearch) {
      # minimal cost with all current candidates, evaluated with the locally standardised data
      sums <- extract_sub_mv(c(0, all.cpts[current, 1], n), x_tmp)
      min.cost <- sum(sums$table[, 3] - colSums(sums$vector^2) / (sums$table[, 2] - sums$table[, 1] + 1))

      # step 4: exhaustive search (Algorithm 2)
      out <- exhaust_sc_mv(cand = cand, sub_sums1 = sub.sums$table, sub_sums2 = sub.sums$vector,
                           strength = pen.exp, log_penalty = log.penalty,
                           n = n, auc = length(current), min_cost = min.cost)
      est.cpts <- c(est.cpts, out$est_cpts)
      current.est.cpts.ind <- all.cpts[all.cpts[, 1] %in% out$est_cpts, 7]
      est.cpts.ind <- c(est.cpts.ind, current.est.cpts.ind)

      # steps 5, 6: removal of candidates
      rm.set <- c(j, current.est.cpts.ind)
      if (length(current.est.cpts.ind) > 0) {
        rm.set <- c(rm.set, cand.ind[cand.ind %in% min(current.est.cpts.ind):max(current.est.cpts.ind)])
        if (li_final) rm.set <- c(rm.set, cand.ind[cand.ind <= max(current.est.cpts.ind)])
        if (ri_final) rm.set <- c(rm.set, cand.ind[cand.ind >= min(current.est.cpts.ind)])
      }
      pool <- setdiff(pool, rm.set)
      cand_used[rm.set] <- TRUE
      rule.seq <- setdiff(rule.seq, rm.set)
      current <- c(pool, est.cpts.ind)
    }
  }
  list(est.cpts = sort(as.vector(est.cpts)), est.cpts.ind = sort(as.vector(est.cpts.ind)))
}

#' Help function: number of conflicting candidates in the local environment of candidate jj
#' @noRd
mv.local.size <- function(jj, est.cpts.ind, all.cpts, current, ac, pool) {
  le <- local.env(jj, est.cpts.ind, all.cpts, current, ac)
  sum(is.element((le$li + 1):(le$ri - 1), pool))
}

#' Help function: standardise data for the Schwarz criterion in a local environment
#'
#' @param cov.method see \link[mosum]{multiscale.localPrune.mv}
#' @param xt data as (p x n) matrix
#' @param ind_tmp segment boundaries in the local environment (as in \code{extract_sub_mv})
#' @param BIC.matrix see \link[mosum]{multiscale.localPrune.mv}
#' @return the (p x n) data matrix multiplied by the inverse square root of the estimated covariance
#' @importFrom stats cov var
#' @noRd
mv.standardise <- function(cov.method, xt, ind_tmp, BIC.matrix = NULL) {
  p <- nrow(xt)
  if (p == 1 || cov.method == 'identity') return(xt) # scaling does not affect the outcome for p = 1
  if (cov.method == 'custom') return(mv.whiten(xt, as.matrix(BIC.matrix), fallback = FALSE))

  # centre each segment in the local environment
  local.ind <- (ind_tmp[1] + 1):ind_tmp[length(ind_tmp)]
  xc <- xt[, local.ind, drop = FALSE]
  for (k in seq_len(length(ind_tmp) - 1)) {
    idx <- (ind_tmp[k] + 1):ind_tmp[k + 1] - ind_tmp[1]
    xc[, idx] <- xc[, idx, drop = FALSE] - rowMeans(xc[, idx, drop = FALSE])
  }

  if (cov.method == 'manual.centering.diag') {
    return(xt / sqrt(apply(xc, 1, var)))
  }
  Sigma <- switch(cov.method,
                  'switch' = ,
                  'manual.centering' = if (p > 1) cov(t(xc)) else var(c(xc)),
                  'Ledoit-Wolf' = lw.cov(t(xc), target = 'diagonal')$cov,
                  'Ledoit-Wolf_identity' = lw.cov(t(xc), target = 'identity')$cov,
                  'Ledoit-Wolf_spherical' = lw.cov(t(xc), target = 'spherical')$cov,
                  stop('Unknown cov.method'))
  mv.whiten(xt, as.matrix(Sigma), fallback = (cov.method == 'switch'))
}

#' Help function: multiply data by the inverse square root of Sigma
#'
#' @param fallback if \code{TRUE}, use \code{diag(diag(Sigma))} when Sigma is (close to) singular,
#' otherwise raise an error
#' @noRd
mv.whiten <- function(xt, Sigma, fallback = FALSE) {
  if (nrow(xt) == 1) return(xt / sqrt(c(Sigma)))
  eig <- eigen(Sigma, symmetric = TRUE)
  if (any(eig$values <= 1e-10)) {
    if (fallback) {
      return(xt / sqrt(diag(Sigma)))
    } else {
      stop('Covariance matrix estimate for the Schwarz criterion is not positive definite; ',
           'consider cov.method = \'switch\' or \'manual.centering.diag\'')
    }
  }
  Q <- eig$vectors
  (Q %*% (t(Q) / sqrt(eig$values))) %*% xt
}

#' Help function: Ledoit-Wolf shrinkage covariance estimator
#'
#' @param X (n x p) data matrix, assumed to be centred
#' @param target shrinkage target; one of \code{"diagonal"}, \code{"spherical"} and \code{"identity"}
#' @noRd
lw.cov <- function(X, target = c('diagonal', 'spherical', 'identity')) {
  target <- match.arg(target)
  n <- nrow(X)
  p <- ncol(X)
  S <- crossprod(X) / (n - 1)
  F <- switch(target,
              'diagonal' = diag(diag(S)),
              'spherical' = diag(sum(diag(S)) / p, p),
              'identity' = diag(1, p))
  # shrinkage intensity
  S2 <- crossprod(X^2) / (n - 1)
  beta_tilde <- sum(S2 - S^2)
  delta_hat <- sum((S - F)^2)
  gamma_hat <- max(0, min(1, beta_tilde / delta_hat / (n - 1)))
  list(cov = gamma_hat * F + (1 - gamma_hat) * S, shrinkage = gamma_hat, sample_cov = S, target = F)
}

#' Plotting the output from multiscale multivariate MOSUM procedure
#'
#' Plotting method for S3 objects of class \code{multiscale.mv.cpts}; the input time series is plotted
#' along with the estimated piecewise constant signal and the estimated change points.
#' @method plot multiscale.mv.cpts
#' @param x a \code{multiscale.mv.cpts} object
#' @param cpts.col a specification for the color of the vertical lines at
#' the change point estimators, see \link[graphics]{par}
#' @param xlab graphical parameter
#' @param ... additional graphical arguments, see \link[graphics]{matplot}
#' @examples
#' set.seed(123)
#' x <- matrix(rnorm(1500), 500, 3)
#' x[201:350, 1:2] <- x[201:350, 1:2] + 1.5
#' mlp <- multiscale.localPrune.mv(x)
#' plot(mlp)
#' @export
plot.multiscale.mv.cpts <- function(x, cpts.col = 'red', xlab = 'Time', ...) {
  mv.plot.data(x$x, x$time, x$cpts, cpts.col, xlab, ...)
}

#' Summary of change points estimated by multiscale multivariate MOSUM procedure
#'
#' Summary method for objects of class \code{multiscale.mv.cpts}
#' @method summary multiscale.mv.cpts
#' @param object a \code{multiscale.mv.cpts} object
#' @param ... not in use
#' @details Provide information about each estimated change point,
#' including the bandwidths used for its detection, associated approximate p-value and (scaled) jump size.
#' @examples
#' set.seed(123)
#' x <- matrix(rnorm(1500), 500, 3)
#' x[201:350, 1:2] <- x[201:350, 1:2] + 1.5
#' mlp <- multiscale.localPrune.mv(x)
#' summary(mlp)
#' @export
summary.multiscale.mv.cpts <- function(object, ...) {
  cat(paste0('change points detected in ', ncol(object$x), '-dimensional data'))
  mv.cat.settings(object)
  cat(paste0('\n pruned with ', object$cov.method, ' covariance estimate, ', object$rule, ' rule and ',
             object$penalty, ' penalty with exponent ', object$pen.exp))
  cat('\n\n')
  if (length(object$cpts) > 0) {
    ans <- object$cpts.info
    ans$p.value <- signif(ans$p.value, 3)
    ans$jump <- round(ans$jump, 3)
    print(ans, print.gap = 3)
  } else cat('no change point is found')
  cat('\n')
}

#' Change points estimated by multiscale multivariate MOSUM procedure
#'
#' Print method for objects of class \code{multiscale.mv.cpts}
#' @method print multiscale.mv.cpts
#' @param x a \code{multiscale.mv.cpts} object
#' @param ... not in use
#' @examples
#' set.seed(123)
#' x <- matrix(rnorm(1500), 500, 3)
#' x[201:350, 1:2] <- x[201:350, 1:2] + 1.5
#' mlp <- multiscale.localPrune.mv(x)
#' print(mlp)
#' @export
print.multiscale.mv.cpts <- function(x, ...) {
  cat(paste0('change points detected in ', ncol(x$x), '-dimensional data'))
  mv.cat.settings(x)
  cat('\n\n  ')
  if (length(x$cpts) == 0) cat('no change point is found') else cat(x$cpts)
  cat('\n')
}
