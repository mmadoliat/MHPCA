# =============================================================================
# sfpca_nc.R -- Sparse FPCA of Nie & Cao (2020, CSDA 152:107016), ported from the
# authors' public code (github.com/caojiguo/sparseFPCA: fscad.R + code_supple.R).
# Changes from the authors' script (algorithm unchanged):
#   * wrapped as a function; W_m passed explicitly (was a global); magrittr/dplyr removed
#   * domain length (60 in their example) taken from the basis in the AIC formula
#   * the final normalised estimate is recomputed from the last fscad update
#   * tuning: (lambda, gamma_R) chosen by the authors' reconstruction AIC over a grid
# Requires: fda, DiceKriging (SCAD, SCAD.derivative)
# =============================================================================
fscad_beta <- function(Y, lambda, gamma_r, gamma, bspi, reg_mat, W_m) {   # authors' fscad.R
  X <- reg_mat
  R <- fda::inprod(bspi, bspi); r <- fda::inprod(bspi, bspi, 2, 2)
  L <- bspi$rangeval[2] - bspi$rangeval[1]; M <- length(W_m)
  W0 <- function(beta_j) {
    zero <- NULL
    wi <- function(i) {
      bn <- sqrt(as.numeric(t(beta_j) %*% W_m[[i]] %*% beta_j))
      if (bn < 1e-8) { zero <- c(i:i + 4); res <- matrix(0, bspi$nbasis, bspi$nbasis)   # (sic) as in fscad.R
      } else {
        t1 <- DiceKriging::SCAD.derivative(sqrt(M / L) * bn, lambda = lambda)
        t2 <- bn * sqrt(L / M); res <- t1 / t2 * W_m[[i]]
      }
      list(res = res, zero = zero)
    }
    rl <- lapply(seq_len(M), wi)
    zero <- unique(do.call(c, lapply(rl, function(x) ifelse(is.null(x[[2]]), 0, x[[2]]))))
    list(W = Reduce("+", lapply(rl, `[[`, 1)) * 0.5, zero = zero)
  }
  beta_now <- runif(bspi$nbasis, -10, 10); beta_before <- rep(0, bspi$nbasis)
  non_zeros <- 1:bspi$nbasis; thr <- 1; i <- 1
  while (thr > 1e-3 || i == 1) {
    w0 <- W0(beta_now)
    non_zeros <- intersect(non_zeros, setdiff(1:bspi$nbasis, w0$zero))
    Xn <- X[, non_zeros, drop = FALSE]
    b <- solve(t(Xn) %*% Xn + nrow(X) * gamma * R[non_zeros, non_zeros] + nrow(X) * gamma_r * r[non_zeros, non_zeros] +
                 nrow(X) * w0$W[non_zeros, non_zeros], t(Xn) %*% Y, tol = 1e-20)
    beta_now <- rep(0, bspi$nbasis); beta_now[non_zeros] <- b[, 1]
    thr <- max(abs(beta_now - beta_before)); beta_before <- beta_now; i <- i + 1
    if (i > 500) break
  }
  beta_now
}

sfpca_nc_fit <- function(simfds, basisobj, npc, lambda, gamma_ridge, gamma_R, pca_lambda, maxit = 20) {
  kn <- unique(c(basisobj$rangeval[1], basisobj$params, basisobj$rangeval[2]))   # breakpoints (knots() has no basisfd method in fda 6.x)
  W_m <- lapply(seq_len(length(kn) - 1), function(i) fda::eval.penalty(basisobj, fda::int2Lfd(0), rng = c(kn[i], kn[i + 1])))
  D2fdPar <- fda::fdPar(basisobj, fda::int2Lfd(2), pca_lambda)
  fpca_basis <- fda::pca.fd(simfds, npc, D2fdPar, centerfns = FALSE)
  lambdas_pc_basis <- colMeans(fpca_basis$scores^2)
  reg_mat <- fda::inprod(simfds, basisobj)
  lambda_1 <- rep(lambda, npc)
  Y_mats <- fda::inprod(simfds, fpca_basis$harmonics)
  fit_all <- function(Y) do.call(cbind, lapply(1:ncol(Y), function(x)
    fscad_beta(Y[, x], lambda_1[x], gamma_R, gamma_ridge, basisobj, reg_mat, W_m)))
  coefs_fd <- fit_all(Y_mats)
  Y_before <- Y_mats; Y_before[] <- 0; threshold <- 1; j <- 1
  while (threshold > 1e-2) {
    if (j > maxit) break
    j <- j + 1
    ests <- fda::fd(coefs_fd, basisobj)
    fl <- which(as.numeric(fda::inprod(ests)) < 0); if (length(fl)) { coefs_fd[, fl] <- -coefs_fd[, fl]; ests <- fda::fd(coefs_fd, basisobj) }
    betascores <- fda::inprod(ests, fpca_basis$harmonics)
    betascores <- betascores * matrix(lambdas_pc_basis, nrow(betascores), length(lambdas_pc_basis), byrow = TRUE)
    pca_coefs <- coef(fpca_basis$harmonics)
    betatilda <- fda::fd(pca_coefs %*% t(betascores), fpca_basis$harmonics$basis)
    bp <- fda::pca.fd(betatilda, npc, centerfns = FALSE)
    bps <- t(apply(bp$scores, 1, function(x) x / sqrt(colSums(bp$scores^2))))
    afd_coefs <- coef(bp$harmonics) %*% t(bps)
    afds <- fda::fd(afd_coefs, bp$harmonics$basis)
    fl <- which(as.numeric(fda::inprod(afds)) < 0); if (length(fl)) { afd_coefs[, fl] <- -afd_coefs[, fl]; afds <- fda::fd(afd_coefs, bp$harmonics$basis) }
    Y_mats <- fda::inprod(simfds, afds)
    threshold <- 1
    if (j > 2) { Y_before <- Y_before[, apply(cor(Y_before, Y_mats), 1, which.max)]; threshold <- max(abs(Y_before - Y_mats)) }
    Y_before <- Y_mats
    coefs_fd <- fit_all(Y_mats)
  }
  ests <- fda::fd(coefs_fd, basisobj)
  nrm <- sqrt(pmax(diag(fda::inprod(ests, ests)), 1e-300))
  estsn <- fda::fd(coefs_fd / matrix(nrm, nrow(coefs_fd), ncol(coefs_fd), byrow = TRUE), basisobj)
  scores0 <- fda::inprod(simfds, estsn); vars0 <- apply(scores0, 2, var); o <- order(vars0, decreasing = TRUE)
  estsn <- estsn[o]; scores0 <- scores0[, o, drop = FALSE]
  # authors' AIC (Step 3.4)
  L <- basisobj$rangeval[2] - basisobj$rangeval[1]
  fit <- fda::fd(coef(estsn) %*% t(scores0), basisobj)
  mse <- mean(sqrt(diag(fda::inprod(fit - simfds, fit - simfds)) / L))
  k <- sum(abs(coef(estsn)) > 1e-3); n <- ncol(coef(simfds))
  list(estsn = estsn, scores = scores0, AIC = 2 * k + n * log(mse), k = k, iters = j,
       zero_coef = colSums(abs(coef(estsn)) < 1e-8))
}

# grid search over (lambda, gamma_R) by AIC; returns the selected fit plus the grid table
sfpca_nc <- function(simfds, basisobj, npc, lambdas, gamma_Rs, gamma_ridge, pca_lambda, seed = 1) {
  tab <- expand.grid(lambda = lambdas, gamma_R = gamma_Rs); tab$AIC <- NA; best <- NULL
  for (g in seq_len(nrow(tab))) {
    set.seed(seed)
    f <- tryCatch(sfpca_nc_fit(simfds, basisobj, npc, tab$lambda[g], gamma_ridge, tab$gamma_R[g], pca_lambda), error = function(e) NULL)
    if (is.null(f) || !is.finite(f$AIC)) next
    tab$AIC[g] <- f$AIC
    if (is.null(best) || f$AIC < best$AIC) { best <- f; best$lambda <- tab$lambda[g]; best$gamma_R <- tab$gamma_R[g] }
  }
  best$grid <- tab; best
}
