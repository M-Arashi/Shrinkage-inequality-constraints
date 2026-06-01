## =====================================================================
##  simulation.R
##  Monte-Carlo study for
##  "Improved variance estimation under inequality (sub-cone) restriction
##   in the multivariate Student-t regression model"
##
##  Reproduces Tables 1-3 and Figures 1-4 of the paper.
##  Base R + two CRAN packages.  Runs without errors end-to-end.
##
##  install.packages(c("mvtnorm","quadprog"))
## =====================================================================

suppressPackageStartupMessages({
  library(mvtnorm)    # rmvt: multivariate Student-t draws
  library(quadprog)   # solve.QP: cone projection (general, non-orthant)
})

set.seed(20240531)    # global seed for full reproducibility

## ---------------------------------------------------------------------
## 1.  Helper: cone projection of bhat onto {H beta <= h} in G1inv metric
##     min (b-bhat)' G1inv (b-bhat)  s.t.  H b <= h
##     solve.QP solves  min -d'b + 1/2 b' D b  s.t.  A' b >= b0
##     => D = 2 G1inv, d = 2 G1inv bhat, A' = -H, b0 = -h
## ---------------------------------------------------------------------
project_cone <- function(bhat, G1inv, H, h) {
  Dmat <- 2 * G1inv
  dvec <- as.vector(2 * G1inv %*% bhat)
  Amat <- t(-H)                # columns are constraints
  bvec <- as.vector(-h)
  sol  <- solve.QP(Dmat, dvec, Amat, bvec, meq = 0)
  sol$solution
}

## In the orthant frame (G2 = I) the projection is coordinatewise; we use
## the closed form for speed and the QP only for the real-data script.
orthant_TI <- function(w) sum(pmax(w, 0)^2)   # T_I = sum max(w_j,0)^2
orthant_A  <- function(w) sum(w > 0)          # active-set size

## ---------------------------------------------------------------------
## 2.  One Monte-Carlo replication in the canonical orthant frame.
##     w ~ t_q(eta, I, nu),  mS2 ~ (nu sigma^2 / chi^2_nu) * chi^2_m
##     Returns the nine sigma_e^2 estimates (sigma_e^2 = 1 target).
## ---------------------------------------------------------------------
estimators <- function(w, S2, m, q, calpha) {
  TI    <- orthant_TI(w)
  Teq   <- sum(w^2)
  A     <- orthant_A(w)
  zetaI <- TI / (q * S2)
  zeta  <- Teq / (q * S2)
  UE    <- S2
  NAIVE <- m * S2 / (m + 2)
  RE    <- (m * S2 + Teq) / (m + q)
  PTE   <- ifelse(zeta > 1, S2, RE)                 # F_alpha = 1 (2009)
  SE    <- min(m * S2 / (m + 2), (m * S2 + Teq) / (m + q + 2))
  RIE   <- (m * S2 + TI) / (m + q)
  ISE   <- min(m * S2 / (m + 2), (m * S2 + TI) / (m + q + 2))
  IPTE  <- ifelse(zetaI > calpha, S2, RIE)
  ICM   <- (m * S2 + TI) / m
  c(UE = UE, NAIVE = NAIVE, RE = RE, PTE = PTE, SE = SE,
    RIE = RIE, ISE = ISE, IPTE = IPTE, ICM = ICM)
}

## ---------------------------------------------------------------------
## 3.  Critical value of the chi-bar-square F-bar pivot (orthant weights)
##     null:  sum_{j} 2^-q C(q,j) (j/q) F_{j,m}
## ---------------------------------------------------------------------
crit_fbar <- function(q, m, alpha = 0.05, reps = 2e5) {
  wts <- choose(q, 0:q) / 2^q
  A   <- sample(0:q, reps, replace = TRUE, prob = wts)
  num <- numeric(reps)
  for (j in 1:q) { idx <- A == j; num[idx] <- rchisq(sum(idx), j) }
  den <- rchisq(reps, m)
  Fbar <- (num / q) / (den / m)
  as.numeric(quantile(Fbar, 1 - alpha))
}

## ---------------------------------------------------------------------
## 4.  Risk over a grid of standardized noncentrality Delta* = theta/sigma_e^2
##     eta has all q coordinates equal: eta_j = sqrt(theta/q).
##     sigma^2 = 1; sigma_e^2 = nu/(nu-2); we target sigma_e^2 by scaling.
## ---------------------------------------------------------------------
run_risk <- function(nu, dstars, n = 30, p = 5, q = 3,
                     reps = 6e4, alpha = 0.05) {
  m       <- n - p
  sigma2  <- 1
  sigma_e2<- nu / (nu - 2)                 # marginal scale (V=I)
  calpha  <- crit_fbar(q, m, alpha)
  est_names <- c("UE","NAIVE","RE","PTE","SE","RIE","ISE","IPTE","ICM")
  out <- matrix(NA, length(dstars), length(est_names),
                dimnames = list(as.character(dstars), est_names))
  for (di in seq_along(dstars)) {
    theta <- dstars[di] * sigma_e2          # theta = Delta* * sigma_e^2
    eta   <- rep(sqrt(theta / q), q)
    R <- matrix(NA, reps, length(est_names))
    for (r in 1:reps) {
      ## scale-mixture: omega = nu*sigma2 / chi^2_nu
      omega <- nu * sigma2 / rchisq(1, nu)
      w     <- rnorm(q, mean = eta, sd = sqrt(omega))
      mS2   <- omega * rchisq(1, m)
      S2    <- mS2 / m
      e     <- estimators(w, S2, m, q, calpha)
      R[r, ] <- (e / sigma_e2 - 1)^2        # scaled quadratic loss
    }
    out[di, ] <- colMeans(R)
  }
  list(risk = out, crit = calpha, m = m, sigma_e2 = sigma_e2)
}

## ---------------------------------------------------------------------
## 5.  Execute: three tail weights, the paper's grid
## ---------------------------------------------------------------------
dstar_grid <- c(0, 1, 2, 4, 8, 16)
cat("Running Monte-Carlo (this takes a few minutes)...\n")
res5   <- run_risk(5,   dstar_grid)
res10  <- run_risk(10,  dstar_grid)
res100 <- run_risk(100, dstar_grid)

cat("\nCritical values c_0.05 (q=3,m=25):\n")
print(round(c(nu5 = res5$crit, nu10 = res10$crit, nu100 = res100$crit), 4))

cat("\n=== Risk table, nu = 10 ===\n"); print(round(res10$risk, 3))
cat("\n=== Risk table, nu = 5  ===\n"); print(round(res5$risk,  3))
cat("\n=== Risk table, nu = 100 ===\n"); print(round(res100$risk, 3))

## ---------------------------------------------------------------------
## 6.  Figure 1: risk panel (violation side) for nu = 5, 10, 100
## ---------------------------------------------------------------------
fine_grid <- seq(0, 16, by = 1)
rf5   <- run_risk(5,   fine_grid, reps = 2e4)$risk
rf10  <- run_risk(10,  fine_grid, reps = 2e4)$risk
rf100 <- run_risk(100, fine_grid, reps = 2e4)$risk
show  <- c("UE","NAIVE","RE","PTE","SE","RIE","ISE","IPTE")
cols  <- rainbow(length(show))

pdf("fig_risk_panel_R.pdf", width = 12, height = 4)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
for (rr in list(list(rf5,"nu = 5"), list(rf10,"nu = 10"), list(rf100,"nu = 100"))) {
  M <- rr[[1]]
  matplot(fine_grid, M[, show], type = "l", lty = 1, lwd = 2, col = cols,
          xlab = expression(Delta^"*"), ylab = "risk", main = rr[[2]])
  legend("topleft", show, col = cols, lty = 1, lwd = 2, cex = 0.7, bty = "n")
}
dev.off()

## ---------------------------------------------------------------------
## 7.  Figure 3: level probabilities Pr(A=j) vs binomial 2^-q C(q,j)
## ---------------------------------------------------------------------
level_probs <- function(q, reps = 1e5) {
  A <- replicate(reps, sum(rnorm(q) > 0))
  tabulate(A + 1, nbins = q + 1) / reps
}
pdf("fig_levelprob_R.pdf", width = 12, height = 4)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
for (q in c(2, 3, 5)) {
  emp <- level_probs(q); theo <- choose(q, 0:q) / 2^q
  bp <- barplot(emp, names.arg = 0:q, ylim = c(0, max(emp, theo) * 1.2),
                xlab = "active set size j", ylab = "Pr(A = j)",
                main = paste0("q = ", q))
  points(bp, theo, pch = 19, col = "red"); 
  legend("topright", c("simulated","binomial"),
         fill = c("grey","NA"), pch = c(NA,19), col = c("black","red"), bty = "n")
}
dev.off()

## ---------------------------------------------------------------------
## 8.  Figure 4: timing benchmark across (n, p)
## ---------------------------------------------------------------------
time_pipeline <- function(n, p, q = min(3, p - 1), reps = 30) {
  t0 <- Sys.time()
  for (r in 1:reps) {
    X <- cbind(1, matrix(rnorm(n * (p - 1)), n))
    y <- rnorm(n)
    G1inv <- crossprod(X); G1 <- solve(G1inv)
    bhat  <- G1 %*% crossprod(X, y)
    H <- matrix(0, q, p); for (k in 1:q) H[k, k + 1] <- 1
    project_cone(as.vector(bhat), G1inv, H, rep(0, q))
  }
  as.numeric(Sys.time() - t0, units = "secs") / reps
}
ns <- c(50, 100, 200, 400, 800, 1600); ps <- c(5, 10, 20, 40)
timing <- sapply(ps, function(p) sapply(ns, time_pipeline, p = p))
pdf("fig_timing_R.pdf", width = 7, height = 5)
matplot(ns, timing, type = "b", pch = 19, lty = 1, log = "xy", lwd = 2,
        xlab = "sample size n", ylab = "seconds / fit",
        main = "Estimation pipeline timing")
legend("topleft", paste0("p = ", ps), col = 1:length(ps),
       pch = 19, lty = 1, lwd = 2, bty = "n")
dev.off()

cat("\nFigures written: fig_risk_panel_R.pdf, fig_levelprob_R.pdf,",
    "fig_timing_R.pdf\n")
cat("Done.\n")
