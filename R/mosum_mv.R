#' MOSUM procedure for multiple change point estimation in multivariate data
#'
#' Computes the multivariate MOSUM detector, detects (multiple) change points
#' in the mean of a multivariate time series and estimates their locations.
#' @param x input data, a \code{numeric} matrix (or an object coercible to one
#' with \code{as.matrix}, such as a \code{data.frame} or a multivariate \code{ts} object)
#' with \code{n} rows (time points) and \code{p} columns (variables)
#' @param G an integer value for the moving sum bandwidth;
#' \code{G} should be less than \code{n/2}.
#' Alternatively, a number between \code{0} and \code{0.5} describing the moving sum bandwidth
#' relative to \code{n} can be given
#' @param G.right if \code{G.right != G}, the asymmetric bandwidth \code{(G, G.right)} will be used;
#' if \code{max(G, G.right)/min(G, G.right) > 4}, a warning message is generated
#' @param var.est.method how the (local) covariance matrix is estimated;
#' possible values are
#' \describe{
#'    \item{\code{"mosum.diagonal"}}{diagonal matrix with the component-wise
#'    MOSUM variance estimators on the diagonal, averaged over the left and right summation windows}
#'    \item{\code{"mosum.full"}}{full MOSUM covariance estimator, averaged over the left and right summation windows;
#'    requires \code{min(G, G.right) > p} and may be unstable for moderate to large \code{p}}
#'    \item{\code{"custom"}}{a single, fixed \code{p x p} covariance matrix is to be parsed by the user
#'    with \code{var.custom}}
#' }
#' The weight matrix of the MOSUM statistic is the inverse of the estimated covariance matrix.
#' For candidate generation with multiple bandwidths, using both \code{"mosum.full"} and \code{"mosum.diagonal"}
#' is recommended when \code{p <= 3}, and \code{"mosum.diagonal"} only when \code{p >= 4},
#' see Section 3.2 of the reference and \link[mosum]{multiscale.localPrune.mv}
#' @param var.custom a symmetric, positive definite \code{p x p} matrix;
#' use iff \code{var.est.method = "custom"}
#' @param boundary.extension a logical value indicating whether the boundary
#' values should be filled-up with CUSUM values
#' @param threshold string indicating which threshold should be used to determine significance;
#' with \code{G = min(G, G.right)}, \code{K = min(G, G.right)/max(G, G.right)} and \code{e = -log(-log(1 - alpha))},
#' possible values are
#' \describe{
#'    \item{\code{"LHD-AP"}}{(default) Linearized High-Dimensional Approximate threshold
#'    \code{sqrt(p) + sqrt(log(n/G)) + (log(log(n/G))/2 + log(2(K^2 + K + 1)/((K + 1)sqrt(pi))) + e)/(2 sqrt(log(n/G)))},
#'    obtained by a Taylor expansion of the HD-AP threshold. It always yields fewer false positives than HD-AP
#'    and shows good finite sample behaviour regardless of \code{p}, although it does not
#'    control the family-wise error rate asymptotically. Recommended with \code{alpha = 0.05}, see Section 3.1 of the reference}
#'    \item{\code{"HD-AP"}}{High-Dimensional Approximate threshold
#'    \code{sqrt(p + sqrt(p)(e/sqrt(log(n/G)) + 2 sqrt(log(n/G)) + (log(log(n/G))/2 + log(2(K^2 + K + 1)/((K + 1)sqrt(pi))))/sqrt(log(n/G))))},
#'    which approximates the asymptotic threshold in settings where \code{p} is large; it is expected to give a good
#'    approximation to the quantiles of the maximum of the MOSUM statistic only when \code{n}, \code{G} and \code{p} are large}
#'    \item{\code{"FD-EX"}}{Fixed-Dimension Exact threshold, obtained from extreme-value asymptotics with fixed \code{p};
#'    it asymptotically controls the family-wise error rate at level \code{alpha} and coincides with
#'    \link[mosum]{mosum.criticalValue} for \code{p = 1}. However, it does not increase with \code{p}
#'    (and can even become negative), so that it does not control false positives in finite samples of multivariate data}
#'    \item{\code{"custom"}}{a user-defined numerical value parsed with \code{threshold.custom}}
#' }
#' @param alpha a numeric value for the significance level with
#' \code{0 < alpha < 1}; ignored if \code{threshold = "custom"}
#' @param threshold.custom a numeric value greater than 0 for the threshold of significance;
#' use iff \code{threshold = "custom"}
#' @param criterion string indicating how to determine whether each point \code{k} at which MOSUM statistic
#' exceeds the threshold is a change point; possible values are
#' \describe{
#'    \item{\code{"eta"}}{there is no larger exceeding in an \code{eta*G} environment of \code{k}}
#'    \item{\code{"epsilon"}}{\code{k} is the maximum of its local exceeding environment, which has at least size \code{epsilon*G}}
#' }
#' @param eta a positive numeric value for the minimal mutual distance of
#' changes, relative to moving sum bandwidth (iff \code{criterion = "eta"})
#' @param epsilon a numeric value in (0,1] for the minimal size of exceeding
#' environments, relative to moving sum bandwidth (iff \code{criterion = "epsilon"})
#' @return S3 object of class \code{mosum.mv.cpts}, which contains the following fields:
#'    \item{x}{input data (as an \code{n x p} matrix)}
#'    \item{time}{time stamps of the input data (\code{time(x)} for \code{ts} objects, \code{1:n} otherwise)}
#'    \item{G.left, G.right}{left and right summation bandwidths}
#'    \item{var.est.method, var.custom, boundary.extension}{input parameters}
#'    \item{stat}{a series of (multivariate) MOSUM statistic values; the first \code{G} and last \code{G.right} values are \code{NA} iff \code{boundary.extension = FALSE}}
#'    \item{threshold, alpha, threshold.custom}{input parameters}
#'    \item{threshold.value}{threshold value of the corresponding MOSUM test}
#'    \item{criterion, eta, epsilon}{input parameters}
#'    \item{cpts}{a vector containing the estimated change point locations}
#'    \item{cpts.info}{data frame containing information about change point estimators including detection bandwidths,
#'    proxy p-values for the corresponding MOSUM statistics (derived from the LHD-AP threshold, whichever threshold is used) and (scaled) size of jumps}
#' @details The MOSUM statistic at time \code{k} is the Mahalanobis norm of the (scaled) difference between the
#' sample means of the \code{G} observations before and the \code{G.right} observations after \code{k},
#' standardised by the estimated (local) covariance matrix.
#' For univariate data, see \link[mosum]{mosum}.
#' @references H. Cho, C. Kirch and N. Stoffregen (2026)
#' Multivariate data segmentation via multiscale moving sum procedures with localized pruning.
#' @references B. Eichinger and C. Kirch (2018)
#' A MOSUM procedure for the estimation of multiple random change-points.
#' \emph{Bernoulli}, Volume 24, Number 1, pp. 526-564.
#' @examples
#' set.seed(123)
#' n <- 600; p <- 4
#' mu <- matrix(0, n, p)
#' mu[201:400, 1:2] <- 1.5
#' mu[401:600, 3] <- -2
#' x <- mu + matrix(rnorm(n * p), n, p)
#' m <- mosum.mv(x, G = 50)
#' print(m)
#' summary(m)
#' par(mfrow = c(2, 1), mar = c(2.5, 2.5, 2.5, .5))
#' plot(m, display = "data")
#' plot(m, display = "mosum")
#' @seealso \link[mosum]{multiscale.localPrune.mv}
#' @export
mosum.mv <- function(x, G, G.right = G,
                     var.est.method = c('mosum.diagonal', 'mosum.full', 'custom'),
                     var.custom = NULL, boundary.extension = TRUE,
                     threshold = c('LHD-AP', 'HD-AP', 'FD-EX', 'custom'),
                     alpha = .05, threshold.custom = NULL,
                     criterion = c('eta', 'epsilon'), eta = 0.4, epsilon = 0.2) {

  var.est.method <- match.arg(var.est.method)
  threshold <- match.arg(threshold)
  criterion <- match.arg(criterion)

  x.input <- mv.input(x)
  xt <- t(x.input)
  ret <- mosum.mv.help(xt, G = G, G.right = G.right,
                       var.est.method = var.est.method, var.custom = var.custom,
                       boundary.extension = boundary.extension,
                       threshold = threshold, alpha = alpha,
                       threshold.custom = threshold.custom,
                       criterion = criterion, eta = eta, epsilon = epsilon)
  ret$x <- x.input
  ret$time <- mv.time(x)
  ret
}

#' Multivariate MOSUM procedure for data in (p x n) format
#'
#' Workhorse of \link[mosum]{mosum.mv} and \link[mosum]{multiscale.localPrune.mv},
#' operating on the transposed data matrix (one column per time point).
#' @noRd
mosum.mv.help <- function(xt, G, G.right = G,
                          var.est.method = 'mosum.diagonal',
                          var.custom = NULL, boundary.extension = TRUE,
                          threshold = 'LHD-AP', alpha = .05,
                          threshold.custom = NULL,
                          criterion = 'eta', eta = 0.4, epsilon = 0.2) {

  # consistency checks on input
  if (threshold != 'custom') stopifnot(alpha > 0 && alpha < 1)
  stopifnot(criterion != 'epsilon' || epsilon >= 0)
  stopifnot(criterion != 'eta' || eta >= 0)

  n <- ncol(xt)
  p <- nrow(xt)
  m <- mosum.stat.mv(xt, G, G.right, var.est.method, var.custom, boundary.extension)

  G.left <- m$G.left
  G.right <- m$G.right
  G.min <- min(G.right, G.left)
  G.max <- max(G.right, G.left)
  changePoints <- integer(0)

  if (threshold != 'custom' && G.max/G.min > 4) {
    warning('Bandwidths are too unbalanced, \n (G, G.right) satisfying max(G, G.right)/min(G, G.right) <= 4 is recommended')
  }

  threshold_val <- switch(threshold,
    'LHD-AP' = mosum.mv.threshold(n, G.left, G.right, p, alpha)$taylor,
    'HD-AP' = mosum.mv.threshold(n, G.left, G.right, p, alpha)$full,
    'FD-EX' = mosum.mv.criticalValue(n, G.left, G.right, p, alpha),
    'custom' = {
      if (is.null(threshold.custom)) stop('Supply the custom threshold value')
      threshold.custom
    })

  # get exceeding TRUE/FALSE vector
  exceedings <- (m$stat > threshold_val)

  # adjust, in case of no boundary CUSUM extension
  if (!m$boundary.extension) {
    exceedings[n-G.right+1] <- FALSE
  }

  if (criterion == 'epsilon') {
    # get number of subsequent exceedings
    exceedingsCount <- (exceedings) * unlist(lapply(rle(exceedings)$lengths, seq_len))
    # get exceeding-intervals of fitting length
    minIntervalSize <- max(1, (G.min+G.max) / 2 * epsilon)
    intervalEndPoints <- which(diff(exceedingsCount) <= -minIntervalSize)
    intervalBeginPoints <- intervalEndPoints - exceedingsCount[intervalEndPoints] + 1
    if (!m$boundary.extension) {
      # manually adjust right border
      if (exceedings[n-G.right] && !((n-G.right) %in% intervalEndPoints)) {
        lastBeginPoint <- n - G.right - exceedingsCount[n-G.right] + 1
        highestStatPoint <- which.max(m$stat[seq(lastBeginPoint, n-G.right)]) + lastBeginPoint - 1
        if (highestStatPoint-lastBeginPoint >= minIntervalSize/2) {
          intervalEndPoints <- c(intervalEndPoints, n-G.right)
          intervalBeginPoints <- c(intervalBeginPoints, lastBeginPoint)
        }
      }
      # manually adjust left border
      if (exceedings[G.left] && !(G.left %in% intervalBeginPoints)) {
        firstEndPoint <- which(diff(exceedingsCount) < 0)[1]
        highestStatPoint <- which.max(m$stat[seq(G.left, firstEndPoint)]) + G.left - 1
        if (firstEndPoint - highestStatPoint >= minIntervalSize/2) {
          intervalEndPoints <- c(firstEndPoint, intervalEndPoints)
          intervalBeginPoints <- c(G.left, intervalBeginPoints)
        }
      }
    }
    for (i in seq_along(intervalBeginPoints)) {
      changePoint <- intervalBeginPoints[i] +
        which.max(m$stat[(intervalBeginPoints[i]):(intervalEndPoints[i])]) - 1
      changePoints <- c(changePoints, changePoint)
    }
  } else { # (criterion == 'eta')
    localMaxima <- (c((diff.default(m$stat) < 0), NA) & c(NA, diff.default(m$stat) > 0))
    # adjust, in case of no boundary CUSUM extension
    if (!m$boundary.extension) {
      localMaxima[n-G.right] <- TRUE
    }
    p.candidates <- which(exceedings & localMaxima)
    if (length(p.candidates) > 0) {
      changePoints <- eta_criterion_help(p.candidates, m$stat, eta, G.left, G.right)
    }
  }

  est.cpts.info <- data.frame(cpts = changePoints,
                              G.left = rep(G.left, length(changePoints)),
                              G.right = rep(G.right, length(changePoints)),
                              p.value = mosum.mv.proxy.pValue(m$stat[changePoints], n, G.left, G.right, p),
                              jump = sqrt((G.left+G.right)/G.left/G.right)*m$stat[changePoints])

  structure(
    list(x = xt,
         G.left = G.left,
         G.right = G.right,
         var.est.method = m$var.est.method,
         var.custom = m$var.custom,
         boundary.extension = m$boundary.extension,
         stat = m$stat,
         threshold = threshold,
         alpha = alpha,
         threshold.custom = threshold.custom,
         threshold.value = threshold_val,
         criterion = criterion,
         eta = eta,
         epsilon = epsilon,
         cpts = changePoints,
         cpts.info = est.cpts.info),
    class = 'mosum.mv.cpts')
}

#' Multivariate MOSUM statistic
#'
#' Computes the values of the multivariate MOSUM statistic for changes in the mean.
#' @param xt input data as a (p x n) matrix, i.e. one column per time point
#' @param G,G.right,var.est.method,var.custom,boundary.extension see \link[mosum]{mosum.mv}
#' @return S3 object of class \code{mosum.mv.stat}
#' @noRd
mosum.stat.mv <- function(xt, G, G.right = NA, var.est.method = 'mosum.diagonal',
                          var.custom = NULL, boundary.extension = TRUE) {
  stopifnot(is.matrix(xt), is.numeric(xt))
  if (anyNA(xt)) stop('Missing values in x are not supported')
  p <- nrow(xt)
  n <- ncol(xt)

  bw <- mv.bandwidths(G, G.right, n)
  G.left <- bw$G.left
  G.right <- bw$G.right
  if (min(G.left, G.right) < 2) stop('Bandwidths need to be at least 2')

  if (!is.null(var.custom) && var.est.method != 'custom') {
    stop('Use var.est.method = custom when parsing var.custom')
  }
  if (var.est.method == 'mosum.full' && min(G.left, G.right) <= p) {
    stop('var.est.method = mosum.full requires bandwidths larger than the dimension p = ', p)
  }

  sums.left <- rolling_sum_mv(xt, G.left)
  sums.right <- if (G.left == G.right) sums.left else rolling_sum_mv(xt, G.right)

  # unscaled MOSUM statistic (p x n matrix)
  unscaled <- mv.unscaled.stat(sums.left, sums.right, G.left, G.right, n, p)

  # covariance estimation and the quadratic form
  if (var.est.method == 'mosum.diagonal') {
    res <- mv.quadform.diag(unscaled, xt, sums.left, sums.right, G.left, G.right, n, p)
  } else if (var.est.method == 'mosum.full') {
    res <- mv.quadform.full(unscaled, xt, sums.left, sums.right, G.left, G.right, n, p)
  } else if (var.est.method == 'custom') {
    if (is.null(var.custom)) stop('Expecting var.custom to be not NULL for var.est.method = custom')
    var.custom <- as.matrix(var.custom)
    if (!all(dim(var.custom) == p)) stop('Expecting var.custom to be a p x p matrix')
    R <- mv.chol(var.custom)
    res <- list(stat = sqrt(colSums(backsolve(R, unscaled, transpose = TRUE)^2)),
                boundary.vars = list(left = var.custom, right = var.custom))
  } else {
    stop('Unknown variance estimation method')
  }
  stat <- res$stat

  # CUSUM extension to boundary
  if (boundary.extension) {
    bt <- mv.boundary.terms(xt, G.left, G.right)
    if (var.est.method == 'mosum.diagonal') {
      stat[1:G.left] <- sqrt(bt$left$weights *
                               colSums(bt$left$stat^2 / res$boundary.vars$left))
      stat[(n-G.right+1):n] <- sqrt(bt$right$weights *
                                      colSums(bt$right$stat^2 / res$boundary.vars$right))
    } else {
      R.left <- mv.chol(res$boundary.vars$left)
      R.right <- mv.chol(res$boundary.vars$right)
      stat[1:G.left] <- sqrt(bt$left$weights *
                               colSums(backsolve(R.left, bt$left$stat, transpose = TRUE)^2))
      stat[(n-G.right+1):n] <- sqrt(bt$right$weights *
                                      colSums(backsolve(R.right, bt$right$stat, transpose = TRUE)^2))
    }
    stat[n] <- 0
  }

  structure(
    list(x = xt,
         G.left = G.left,
         G.right = G.right,
         var.est.method = var.est.method,
         var.custom = var.custom,
         boundary.extension = boundary.extension,
         stat = stat),
    class = 'mosum.mv.stat')
}

#' Help function: bandwidth handling for multivariate MOSUM procedure
#' @noRd
mv.bandwidths <- function(G, G.right, n) {
  symmetric <- is.na(G.right)
  to.abs <- function(bw, name) {
    if (bw <= 0) stop(name, ' must be positive')
    if (bw < 1) {
      if (bw >= 0.5) stop('Use relative bandwidth between 0 and 0.5')
      bw <- floor(n * bw)
    }
    if (bw >= n/2) stop('Use bandwidth smaller than n/2')
    bw
  }
  G <- to.abs(G, 'G')
  G.right <- if (symmetric) G else to.abs(G.right, 'G.right')
  list(G.left = G, G.right = G.right)
}

#' Help function: unscaled multivariate MOSUM statistic (p x n matrix)
#' @noRd
mv.unscaled.stat <- function(sums.left, sums.right, G.left, G.right, n, p) {
  G.min <- min(G.left, G.right)
  K <- G.min / max(G.left, G.right)
  core <- G.min / G.right * sums.right[, (G.left + 1):n, drop = FALSE] -
    G.min / G.left * sums.left[, 1:(n - G.left), drop = FALSE]
  cbind(matrix(NA_real_, p, G.left - 1), core, matrix(NA_real_, p, 1)) / sqrt((K + 1) * G.min)
}

#' Help function: MOSUM statistic with diagonal covariance estimator
#' @noRd
mv.quadform.diag <- function(unscaled, xt, sums.left, sums.right, G.left, G.right, n, p) {
  x2 <- xt^2
  ss.left <- rolling_sum_mv(x2, G.left)
  ss.right <- if (G.left == G.right) ss.left else rolling_sum_mv(x2, G.right)

  vars.left <- matrix(NA_real_, p, n)
  vars.left[, G.left:n] <- (ss.left[, 1:(n - G.left + 1), drop = FALSE] -
                              sums.left[, 1:(n - G.left + 1), drop = FALSE]^2 / G.left) / (G.left - 1)
  vars.right <- matrix(NA_real_, p, n)
  vars.right[, 1:(n - G.right)] <- (ss.right[, 2:(n - G.right + 1), drop = FALSE] -
                                      sums.right[, 2:(n - G.right + 1), drop = FALSE]^2 / G.right) / (G.right - 1)
  var.est <- (vars.left + vars.right) / 2

  list(stat = sqrt(colSums(unscaled^2 / var.est)),
       boundary.vars = list(left = var.est[, G.left], right = var.est[, n - G.right]))
}

#' Help function: MOSUM statistic with full covariance estimator
#' @noRd
mv.quadform.full <- function(unscaled, xt, sums.left, sums.right, G.left, G.right, n, p) {
  vars.left <- rolling_cov_mv(xt, G.left, sums.left)
  vars.right <- if (G.left == G.right) vars.left else rolling_cov_mv(xt, G.right, sums.right)
  # covariance of the windows (k-G.left+1):k and (k+1):(k+G.right)
  idx <- G.left:(n - G.right)
  var.est <- Map(function(VL, VR) (VL + VR) / 2,
                 vars.left[idx], vars.right[idx + G.right])
  stat <- rep(NA_real_, n)
  stat[idx] <- sqrt(quadform_mv(var.est, unscaled[, idx, drop = FALSE], G.left - 1L))
  list(stat = stat,
       boundary.vars = list(left = var.est[[1]], right = var.est[[length(idx)]]))
}

#' Help function: unscaled CUSUM statistics for boundary extension
#' @noRd
mv.boundary.terms <- function(xt, G.left, G.right) {
  n <- ncol(xt)
  G <- G.left + G.right
  # left boundary: k = 1, ..., G.left, within window 1:G
  mu.left <- rowMeans(xt[, 1:G, drop = FALSE])
  cusum.left <- t(apply(xt[, 1:G.left, drop = FALSE] - mu.left, 1, cumsum))
  if (nrow(xt) == 1) cusum.left <- matrix(cusum.left, nrow = 1)
  weights.left <- G / ((1:G.left) * ((G - 1):G.right))
  # right boundary: k = n-G.right+1, ..., n, within window (n-G+1):n
  win <- xt[, (n - G + 1):n, drop = FALSE]
  cusum.right <- t(apply(win - rowMeans(win), 1, cumsum))
  if (nrow(xt) == 1) cusum.right <- matrix(cusum.right, nrow = 1)
  cusum.right <- cusum.right[, (G.left + 1):G, drop = FALSE]
  j <- (G.left + 1):G
  weights.right <- G / (j * (G - j))
  weights.right[G.right] <- 0 # k = n, where the CUSUM is 0
  list(left = list(stat = cusum.left, weights = weights.left),
       right = list(stat = cusum.right, weights = weights.right))
}

#' Help function: Cholesky factor with informative error message
#' @noRd
mv.chol <- function(Sigma) {
  R <- tryCatch(chol(Sigma), error = function(e) NULL)
  if (is.null(R)) stop('Covariance matrix estimate is not positive definite; ',
                       'consider larger bandwidths or var.est.method = \'mosum.diagonal\'')
  R
}

#' Help function: HD-AP and LHD-AP thresholds for the multivariate MOSUM procedure
#'
#' @return a list with entries \code{full} (HD-AP threshold) and \code{taylor} (LHD-AP threshold)
#' @noRd
mosum.mv.threshold <- function(n, G.left, G.right, p, alpha) {
  if (alpha <= 0 || alpha >= 1) stop('alpha must lie in (0, 1)')
  E <- -log(-log(1 - alpha)) # (1 - alpha)-quantile of the Gumbel distribution
  G.min <- min(G.left, G.right)
  D <- G.min / max(G.left, G.right)
  C <- 2 * ((D^2 + D + 1) / (D + 1))
  log_nG <- log(n / G.min)
  a_t <- sqrt(log_nG)
  b_t <- sqrt(2) * (sqrt(2 * log_nG) + (1 / sqrt(2 * log_nG)) * (log(log_nG) / 2 + log(C / sqrt(pi))))
  x <- E / a_t + b_t
  list(full = sqrt(p + sqrt(p) * x), taylor = sqrt(p) + x / 2)
}

#' Help function: proxy p-value for the multivariate MOSUM statistic
#'
#' Obtained by inverting the LHD-AP threshold with respect to the significance level;
#' it is used for all choices of threshold (including HD-AP, FD-EX and custom thresholds)
#' as a proxy for the significance of a change point estimator, e.g. for sorting candidates
#' by \code{rule = "pval"} in \link[mosum]{multiscale.localPrune.mv}.
#' @noRd
mosum.mv.proxy.pValue <- function(z, n, G.left, G.right, p) {
  G.min <- min(G.left, G.right)
  D <- G.min / max(G.left, G.right)
  C <- 2 * ((D^2 + D + 1) / (D + 1))
  log_nG <- log(n / G.min)
  e_alpha <- 2 * sqrt(log_nG) * (z - sqrt(p) - sqrt(log_nG)) - log(log_nG) / 2 - log(C / sqrt(pi))
  1 - exp(-exp(-e_alpha))
}

#' Help function: multivariate asymptotic shift
#' @noRd
mosum.mv.asymptoticB <- function(x, p, K) {
  2 * log(x) + (p / 2) * log(log(x)) + log((K^2 + K + 1) / (K + 1)) - log(gamma(p / 2))
}

#' Help function: FD-EX threshold, the multivariate extension of the MOSUM asymptotic critical value
#'
#' Coincides with \link[mosum]{mosum.criticalValue} for \code{p = 1}.
#' @noRd
mosum.mv.criticalValue <- function(n, G.left, G.right, p, alpha) {
  G.min <- min(G.left, G.right)
  K <- G.min / max(G.left, G.right)
  (mosum.mv.asymptoticB(n / G.min, p, K) - log(log(1 / sqrt(1 - alpha)))) / mosum.asymptoticA(n / G.min)
}

#' Help function: coerce multivariate input to an n x p numeric matrix
#' @noRd
mv.input <- function(x) {
  if (is.data.frame(x)) x <- data.matrix(x)
  x <- as.matrix(x)
  if (!is.numeric(x)) stop('Expecting numeric input data')
  attr(x, 'tsp') <- NULL
  class(x) <- NULL
  dim(x) <- dim(x)
  storage.mode(x) <- 'double'
  x
}

#' Help function: time stamps of (possibly ts) input
#' @importFrom stats time
#' @noRd
mv.time <- function(x) {
  if (is(x, 'ts')) as.numeric(time(x)) else seq_len(NROW(x))
}

#' Help function: piecewise constant mean fit of an n x p matrix
#' @noRd
mv.fit <- function(x, cpts) {
  brks <- c(0, sort(cpts), nrow(x))
  fhat <- x * 0
  for (kk in seq_len(length(brks) - 1)) {
    int <- (brks[kk] + 1):brks[kk + 1]
    fhat[int, ] <- rep(colMeans(x[int, , drop = FALSE]), each = length(int))
  }
  fhat
}

#' Help function: plot multivariate data with estimated piecewise constant mean
#' @importFrom graphics matplot abline
#' @importFrom grDevices rainbow
#' @noRd
mv.plot.data <- function(x, time, cpts, cpts.col, xlab, ...) {
  p <- ncol(x)
  cols <- if (p <= 8) seq_len(p) else rainbow(p)
  matplot(x = time, y = x, type = 'l', lty = 1, col = cols, xlab = xlab, ylab = '',
          main = 'input data', ...)
  matplot(x = time, y = mv.fit(x, cpts), type = 'l', lty = 1, lwd = 2, col = cols, add = TRUE)
  abline(v = time[cpts], col = cpts.col)
}

#' Plotting the output from multivariate MOSUM procedure
#'
#' Plotting method for S3 objects of class \code{mosum.mv.cpts}
#' @method plot mosum.mv.cpts
#' @param x a \code{mosum.mv.cpts} object
#' @param display which to be plotted against the change point estimators; possible values are
#' \describe{
#'    \item{\code{"data"}}{input time series is plotted along with the estimated piecewise constant signal}
#'    \item{\code{"mosum"}}{MOSUM statistic values are plotted along with the threshold}
#' }
#' @param cpts.col a specification for the color of the vertical lines at
#' the change point estimators, see \link[graphics]{par}
#' @param critical.value.col a specification for the color of the horizontal line
#' indicating the threshold, see \link[graphics]{par}; use iff \code{display = "mosum"}
#' @param xlab graphical parameter
#' @param ... additional graphical arguments, see \link[graphics]{plot}
#' @examples
#' set.seed(123)
#' x <- matrix(rnorm(1200), 400, 3)
#' x[201:400, 1] <- x[201:400, 1] + 1.5
#' m <- mosum.mv(x, G = 40)
#' par(mfrow = c(2, 1), mar = c(2.5, 2.5, 2.5, .5))
#' plot(m, display = "data")
#' plot(m, display = "mosum")
#' @importFrom graphics abline plot
#' @export
plot.mosum.mv.cpts <- function(x, display = c('data', 'mosum'), cpts.col = 'red',
                               critical.value.col = 'blue', xlab = 'Time', ...) {
  display <- match.arg(display)
  if (display == 'mosum') {
    plot(x = x$time, y = x$stat, type = 'l', xlab = xlab, ylab = '', main = 'mosum', ...)
    abline(h = x$threshold.value, col = critical.value.col)
    abline(v = x$time[x$cpts], col = cpts.col)
  } else {
    mv.plot.data(x$x, x$time, x$cpts, cpts.col, xlab, ...)
  }
}

#' Summary of change points estimated by multivariate MOSUM procedure
#'
#' Summary method for objects of class \code{mosum.mv.cpts}
#' @method summary mosum.mv.cpts
#' @param object a \code{mosum.mv.cpts} object
#' @param ... not in use
#' @details Provide information about each estimated change point,
#' including the bandwidths used for its estimation, associated proxy p-value (derived from the LHD-AP threshold) and (scaled) jump size.
#' @examples
#' set.seed(123)
#' x <- matrix(rnorm(1200), 400, 3)
#' x[201:400, 1] <- x[201:400, 1] + 1.5
#' m <- mosum.mv(x, G = 40)
#' summary(m)
#' @export
summary.mosum.mv.cpts <- function(object, ...) {
  cat(paste0('change points detected in ', ncol(object$x), '-dimensional data with bandwidths (',
             object$G.left, ', ', object$G.right, ')'))
  mv.cat.settings(object)
  cat('\n\n')
  if (length(object$cpts) > 0) {
    ans <- object$cpts.info
    ans$p.value <- signif(ans$p.value, 3)
    ans$jump <- round(ans$jump, 3)
    print(ans, print.gap = 3)
  } else cat('no change point is found')
  cat('\n')
}

#' Change points estimated by multivariate MOSUM procedure
#'
#' Print method for objects of class \code{mosum.mv.cpts}
#' @method print mosum.mv.cpts
#' @param x a \code{mosum.mv.cpts} object
#' @param ... not in use
#' @examples
#' set.seed(123)
#' x <- matrix(rnorm(1200), 400, 3)
#' x[201:400, 1] <- x[201:400, 1] + 1.5
#' m <- mosum.mv(x, G = 40)
#' print(m)
#' @export
print.mosum.mv.cpts <- function(x, ...) {
  cat(paste0('change points detected in ', ncol(x$x), '-dimensional data with bandwidths (',
             x$G.left, ', ', x$G.right, ')'))
  mv.cat.settings(x)
  cat('\n\n  ')
  if (length(x$cpts) == 0) cat('no change point is found') else cat(x$cpts)
  cat('\n')
}

#' Help function: print settings of multivariate MOSUM procedures
#' @noRd
mv.cat.settings <- function(object) {
  if (object$threshold == 'custom') {
    cat('\n with custom threshold')
  } else {
    cat(paste0('\n with ', object$threshold, ' threshold at alpha = ', object$alpha))
  }
  cat(paste0(' according to ', object$criterion, '-criterion'))
  if (object$criterion == 'eta') cat(paste0(' with eta = ', object$eta))
  if (object$criterion == 'epsilon') cat(paste0(' with epsilon = ', object$epsilon))
  if (!is.null(object$var.est.method)) {
    cat(paste0('\n and ', paste(object$var.est.method, collapse = ' and '), ' variance estimate'))
  }
}
