gen_mv <- function(n, p, seed, jump = 1.5) {
  set.seed(seed)
  mu <- matrix(0, n, p)
  mu[(n/4 + 1):(n/2), 1:min(2, p)] <- jump
  mu[(3*n/4 + 1):n, p] <- -jump
  Sig <- 0.5^abs(outer(1:p, 1:p, '-'))
  mu + matrix(rnorm(n * p), n, p) %*% chol(Sig)
}

test_that('mosum.mv with p = 1 and custom variance coincides with mosum', {
  for (i in 1:5) {
    x <- testData(model = 'mix', seed = i)$x
    n <- length(x)
    for (be in c(TRUE, FALSE)) {
      m.uni <- mosum(x, G = 20, G.right = 30, var.est.method = 'custom',
                     var.custom = rep(2, n), boundary.extension = be)
      m.mv <- mosum.mv(x, G = 20, G.right = 30, var.est.method = 'custom',
                       var.custom = matrix(2), boundary.extension = be,
                       threshold = 'custom', threshold.custom = m.uni$threshold.value)
      expect_equal(m.mv$stat, m.uni$stat)
      expect_equal(m.mv$cpts, m.uni$cpts)
    }
  }
})

test_that('FD-EX threshold coincides with mosum.criticalValue for p = 1', {
  expect_equal(mosum:::mosum.mv.criticalValue(500, 20, 30, 1, .1),
               mosum.criticalValue(500, 20, 30, .1))
})

test_that('approximate p-value inverts the LHD-AP threshold', {
  for (p in c(1, 3, 10)) {
    thr <- mosum:::mosum.mv.threshold(1000, 40, 60, p, 0.05)$taylor
    expect_equal(mosum:::mosum.mv.proxy.pValue(thr, 1000, 40, 60, p), 0.05)
  }
})

test_that('MOSUM statistic is invariant under permutation of variables', {
  x <- gen_mv(500, 4, 1)
  perm <- c(3, 1, 4, 2)
  for (vm in c('mosum.diagonal', 'mosum.full')) {
    expect_equal(mosum.mv(x, G = 30, var.est.method = vm)$stat,
                 mosum.mv(x[, perm], G = 30, var.est.method = vm)$stat)
  }
})

test_that('MOSUM statistic with full covariance is affine invariant', {
  x <- gen_mv(500, 3, 2)
  A <- matrix(c(2, 1, 0, 0, 1, -1, 1, 0, 3), 3, 3)
  y <- sweep(x %*% A, 2, c(1, -2, 5), '+')
  expect_equal(mosum.mv(x, G = 30, G.right = 40, var.est.method = 'mosum.full')$stat,
               mosum.mv(y, G = 30, G.right = 40, var.est.method = 'mosum.full')$stat)
  Sig <- crossprod(matrix(rnorm(9), 3, 3)) + diag(3)
  expect_equal(mosum.mv(x, G = 30, var.est.method = 'custom', var.custom = Sig)$stat,
               mosum.mv(y, G = 30, var.est.method = 'custom', var.custom = t(A) %*% Sig %*% A)$stat)
})

test_that('MOSUM statistic with diagonal covariance is scale invariant', {
  x <- gen_mv(500, 3, 3)
  y <- sweep(x, 2, c(.1, 5, 30), '*')
  expect_equal(mosum.mv(x, G = 25)$stat, mosum.mv(y, G = 25)$stat)
})

test_that('boundary extension coincides with the CUSUM statistic', {
  x <- gen_mv(400, 3, 4)
  n <- nrow(x); Gl <- 20; Gr <- 30; G <- Gl + Gr
  st <- mosum.mv(x, G = Gl, G.right = Gr, var.est.method = 'custom', var.custom = diag(3))$stat
  cusum <- function(win, j) {
    sqrt(G / (j * (G - j))) * sqrt(sum(colSums(sweep(win[1:j, , drop = FALSE], 2, colMeans(win)))^2))
  }
  expect_equal(st[1:Gl], sapply(1:Gl, cusum, win = x[1:G, ]))
  expect_equal(st[(n - Gr + 1):(n - 1)], sapply((Gl + 1):(G - 1), cusum, win = x[(n - G + 1):n, ]))
  expect_equal(st[n], 0)
})

test_that('different input formats give identical results', {
  x <- gen_mv(400, 3, 5)
  m <- mosum.mv(x, G = 30)
  expect_equal(mosum.mv(as.data.frame(x), G = 30)$stat, m$stat)
  expect_equal(mosum.mv(ts(x, start = 2000, frequency = 12), G = 30)$stat, m$stat)
  expect_equal(mosum.mv(x, G = 30 / 400)$stat, m$stat)
  expect_equal(nrow(m$x), 400)
  expect_equal(ncol(m$x), 3)
})

test_that('change points are detected', {
  for (i in 1:5) {
    x <- gen_mv(800, 5, 10 + i, jump = 2)
    for (vm in c('mosum.diagonal', 'mosum.full')) {
      for (thr in c('LHD-AP', 'HD-AP', 'FD-EX')) {
        m <- mosum.mv(x, G = 60, var.est.method = vm, threshold = thr)
        expect_true(all(sapply(c(200, 400, 600), function(k) any(abs(m$cpts - k) <= 10))))
      }
    }
    for (vm in c('mosum.diagonal', 'all')) {
      mlp <- multiscale.localPrune.mv(x, var.est.method = vm)
      expect_true(all(sapply(c(200, 400, 600), function(k) any(abs(mlp$cpts - k) <= 10))))
      expect_true(all(mlp$cpts %in% mlp$pooled.cpts))
    }
  }
})

test_that('epsilon criterion: set of change points increases with decreasing epsilon', {
  x <- gen_mv(600, 3, 6)
  cpts.prev <- integer(0)
  for (epsilon in (10:1) / 10) {
    cpts <- mosum.mv(x, G = 30, criterion = 'epsilon', epsilon = epsilon, alpha = .5)$cpts
    expect_true(all(cpts.prev %in% cpts))
    cpts.prev <- cpts
  }
})

test_that('all standardisation methods for pruning run', {
  x <- gen_mv(600, 3, 7)
  for (sm in c('shrinkage', 'sample.cov', 'sample.cov.diag')) {
    for (rule in c('jump', 'pval')) {
      mlp <- multiscale.localPrune.mv(x, standard.est.method = sm, rule = rule)
      expect_is(mlp, 'multiscale.mv.cpts')
      expect_true(all(mlp$cpts %in% mlp$pooled.cpts))
    }
  }
  # custom standardisation with the identity matrix: no standardisation
  mlp <- multiscale.localPrune.mv(x, standard.est.method = 'custom', standard.custom = diag(3))
  expect_is(mlp, 'multiscale.mv.cpts')
  expect_error(multiscale.localPrune.mv(x, standard.est.method = 'custom'), 'standard.custom')
  expect_error(multiscale.localPrune.mv(x, cov.method = 'switch'))
})

test_that('standardisation for the Schwarz criterion', {
  set.seed(5)
  xt <- matrix(rnorm(3 * 200), 3, 200) * c(1, 2, 3)
  ind <- c(0, 80, 200)
  xc <- xt
  xc[, 1:80] <- xc[, 1:80] - rowMeans(xc[, 1:80])
  xc[, 81:200] <- xc[, 81:200] - rowMeans(xc[, 81:200])
  S <- cov(t(xc))
  # sample.cov: S^{-1/2} X
  z <- mosum:::mv.standardise('sample.cov', xt, ind)
  expect_equal(tcrossprod(z[, 1:80] - rowMeans(z[, 1:80])) + tcrossprod(z[, 81:200] - rowMeans(z[, 81:200])),
               diag(199, 3), tolerance = 1e-8, check.attributes = FALSE)
  # sample.cov.diag: D^{-1/2} X
  expect_equal(mosum:::mv.standardise('sample.cov.diag', xt, ind), xt / sqrt(diag(S)))
  # custom
  Sig <- matrix(c(2, .5, 0, .5, 1, 0, 0, 0, 1), 3)
  e <- eigen(Sig)
  expect_equal(mosum:::mv.standardise('custom', xt, ind, Sig),
               e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors) %*% xt)
  # shrinkage: Ledoit-Wolf (2004) weight towards the diagonal
  n <- 200
  b2 <- sum(sapply(1:n, function(t) sum((tcrossprod(xc[, t]) - S)^2))) / (n - 1)^2
  g2 <- sum((S - diag(diag(S)))^2)
  rho <- min(1, b2 / g2)
  expect_equal(mosum:::lw.cov(t(xc)), rho * diag(diag(S)) + (1 - rho) * S, tolerance = 1e-2)
  # sample.cov falls back to the diagonal for a singular sample covariance matrix
  xs <- rbind(xt[1:2, ], xt[1, ])
  expect_equal(mosum:::mv.standardise('sample.cov', xs, ind), xs / sqrt(apply(
    cbind(xs[, 1:80] - rowMeans(xs[, 1:80]), xs[, 81:200] - rowMeans(xs[, 81:200])), 1, var)))
  expect_error(mosum:::mv.standardise('custom', xs, ind, matrix(1, 3, 3)), 'not positive definite')
})

test_that('manual thinning of conflicting candidates', {
  x <- gen_mv(600, 3, 8)
  # mutually conflicting candidates (all within each other's detection intervals)
  cpts <- c(140, 145, 148, 150, 151, 155, 160, 300)
  all.cpts <- cbind(cpts, 50, 50, 100, 0.01, seq(1, 2, length.out = length(cpts)))
  for (max.cand in c(2, 4)) {
    expect_warning(lp <- mosum:::local.prune.mv(t(x), all.cpts, 'jump', TRUE, 1.01, 'sample.cov', NULL,
                                                max.cand = max.cand), 'thinning manually')
    expect_true(all(lp$est.cpts %in% cpts))
  }
  # no thinning required with the default limit
  expect_silent(lp <- mosum:::local.prune.mv(t(x), all.cpts, 'jump', TRUE, 1.01, 'sample.cov', NULL))
  expect_true(all(lp$est.cpts %in% cpts))
})

test_that('thresholds agree with the formulae in the reference', {
  n <- 750; G <- 30; alpha <- 0.05; e <- -log(-log(1 - alpha)); L <- log(n / G)
  for (p in c(1, 3, 8)) {
    lhd <- sqrt(p) + sqrt(L) + (log(L) / 2 + log(3 / sqrt(pi)) + e) / (2 * sqrt(L))
    hd <- sqrt(p + sqrt(p) * (e / sqrt(L) + 2 * sqrt(L) + (log(L) / 2 + log(3 / sqrt(pi))) / sqrt(L)))
    fd <- (2 * log(n / G) + p / 2 * log(log(n / G)) - log(2 / 3 * gamma(p / 2)) + log(2) + e) / sqrt(2 * log(n / G))
    x <- matrix(rnorm(n * p), n, p)
    expect_equal(mosum.mv(x, G = G, threshold = 'LHD-AP', alpha = alpha)$threshold.value, lhd)
    expect_equal(mosum.mv(x, G = G, threshold = 'HD-AP', alpha = alpha)$threshold.value, hd)
    expect_equal(mosum.mv(x, G = G, threshold = 'FD-EX', alpha = alpha)$threshold.value, fd)
  }
  # values reported in Section 3.2.1 of the reference
  expect_equal(mosum:::mosum.mv.threshold(750, 30, 30, 3, 0.05)$taylor, 4.663, tolerance = 1e-3)
  expect_equal(mosum:::mosum.mv.threshold(750, 30, 30, 3, 0.1)$taylor, 4.463, tolerance = 1e-3)
  # FD-EX can become negative, see Section 3.1 of the reference
  expect_equal(mosum:::mosum.mv.criticalValue(300, 50, 50, 25, 0.1), -2.38, tolerance = 1e-2)
})

test_that('default weight matrix and standardization follow the recommendations', {
  for (p in c(1, 3, 4)) {
    x <- gen_mv(400, p, 20 + p)
    mlp <- multiscale.localPrune.mv(x)
    expect_equal(mlp$var.est.method, if (p == 1) 'mosum.diagonal' else if (p <= 3) c('mosum.diagonal', 'mosum.full') else 'mosum.diagonal')
    expect_equal(mlp$standard.est.method, 'shrinkage')
    expect_equal(mlp$G[1], 10)
  }
  expect_equal(multiscale.localPrune.mv(gen_mv(600, 12, 30))$G[1], 12)
})

test_that('bandwidths.default respects the dimension', {
  expect_equal(bandwidths.default(1000), bandwidths.default(1000, p = 1))
  expect_equal(bandwidths.default(1000, p = 25)[1], 25)
  expect_equal(bandwidths.default(1000, p = 5)[1], 10)
})

test_that('informative errors', {
  x <- gen_mv(300, 3, 9)
  expect_error(mosum(x, G = 20), 'mosum.mv')
  expect_error(multiscale.localPrune(x), 'multiscale.localPrune.mv')
  expect_error(multiscale.bottomUp(x), 'multiscale.localPrune.mv')
  expect_error(mosum.mv(x, G = 3, var.est.method = 'mosum.full'), 'larger than the dimension')
  expect_error(mosum.mv(x, G = 160), 'smaller than n/2')
  expect_error(mosum.mv(x, G = .6), 'relative bandwidth')
  expect_error(mosum.mv(x, G = 20, var.est.method = 'custom', var.custom = diag(2)), 'p x p')
  expect_error(mosum.mv(x, G = 20, var.est.method = 'custom', var.custom = -diag(3)), 'positive definite')
  expect_error(mosum.mv(x, G = 20, threshold = 'custom'), 'custom threshold')
})

test_that('print, summary and plot methods run', {
  x <- gen_mv(400, 3, 10)
  m <- mosum.mv(x, G = 40)
  mlp <- multiscale.localPrune.mv(x)
  pdf(NULL)
  on.exit(dev.off())
  expect_output(print(m), 'change points')
  expect_output(summary(m), 'change points')
  expect_output(print(mlp), 'change points')
  expect_output(summary(mlp), 'change points')
  plot(m, display = 'data')
  plot(m, display = 'mosum')
  plot(mlp)
})
