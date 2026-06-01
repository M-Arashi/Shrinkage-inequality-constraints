## =====================================================================
##  realdata.R
##  Constrained analysis of the Boston housing data for
##  "Improved variance estimation under inequality (sub-cone) restriction
##   in the multivariate Student-t regression model"
##
##  Reproduces Tables 4-5 and Figure 5 of the paper.
##
##  install.packages(c("MASS","quadprog"))
## =====================================================================

suppressPackageStartupMessages({
  library(MASS)      # Boston data
  library(quadprog)  # cone projection
})

set.seed(20240531)

## ---------------------------------------------------------------------
## 1.  Data and model (V = I, so GLS = OLS)
## ---------------------------------------------------------------------
data(Boston)
feat <- c("rm", "lstat", "nox", "crim", "ptratio", "dis")
X <- as.matrix(cbind(const = 1, Boston[, feat]))
y <- Boston$medv
n <- nrow(X); p <- ncol(X); m <- n - p
nm <- colnames(X)

G1inv <- crossprod(X); G1 <- solve(G1inv)
bhat  <- as.vector(G1 %*% crossprod(X, y))
names(bhat) <- nm
resid <- y - X %*% bhat
S2 <- sum(resid^2) / m

cat(sprintf("n=%d p=%d m=%d\n", n, p, m))
cat("OLS coefficients:\n"); print(round(bhat, 4))
cat(sprintf("S2 (UE) = %.4f,  sigma_e = %.4f\n", S2, sqrt(S2)))

## ---------------------------------------------------------------------
## 2.  Maximum-effect economic priors:  H beta <= h,  q = 4
##     (i)  rm   effect <= 3       :  b_rm     <= 3
##     (ii) nox  penalty <= 12     : -b_nox    <= 12
##     (iii)dis  penalty <= 0.8    : -b_dis    <= 0.8
##     (iv) ptr  penalty <= 0.8    : -b_ptratio<= 0.8
## ---------------------------------------------------------------------
idx <- function(v) which(nm == v)
H <- matrix(0, 4, p); h <- numeric(4)
H[1, idx("rm")]      <-  1; h[1] <- 3
H[2, idx("nox")]     <- -1; h[2] <- 12
H[3, idx("dis")]     <- -1; h[3] <- 0.8
H[4, idx("ptratio")] <- -1; h[4] <- 0.8
q <- nrow(H)

cat("\nH beta_hat - h (positive => violated):\n")
print(round(as.vector(H %*% bhat - h), 4))

## ---------------------------------------------------------------------
## 3.  Cone projection in the information (G1inv) metric via solve.QP
##     min (b-bhat)'G1inv(b-bhat)  s.t.  H b <= h
## ---------------------------------------------------------------------
Dmat <- 2 * G1inv
dvec <- as.vector(2 * G1inv %*% bhat)
Amat <- t(-H); bvec <- as.vector(-h)
sol  <- solve.QP(Dmat, dvec, Amat, bvec, meq = 0)
btil <- sol$solution; names(btil) <- nm

resid_c <- y - X %*% btil
TI    <- sum(resid_c^2) - sum(resid^2)
zetaI <- TI / (q * S2)
A     <- sum(H %*% btil >= h - 1e-5)

cat("\nInequality-restricted coefficients:\n"); print(round(btil, 4))
cat(sprintf("T_I = %.4f,  zeta_I = %.4f,  active set A = %d\n", TI, zetaI, A))

## ---------------------------------------------------------------------
## 4.  Chi-bar-square critical value (q=4, m=499) and the estimators
## ---------------------------------------------------------------------
crit_fbar <- function(q, m, alpha = 0.05, reps = 4e5) {
  wts <- choose(q, 0:q) / 2^q
  Aa  <- sample(0:q, reps, replace = TRUE, prob = wts)
  num <- numeric(reps)
  for (j in 1:q) { ii <- Aa == j; num[ii] <- rchisq(sum(ii), j) }
  den <- rchisq(reps, m)
  as.numeric(quantile((num / q) / (den / m), 1 - alpha))
}
calpha <- crit_fbar(q, m)
cat(sprintf("\nc_0.05 (chi-bar-square, q=%d,m=%d) = %.4f\n", q, m, calpha))
cat(sprintf("Decision: zeta_I=%.3f %s c_alpha=%.3f -> restriction %s\n",
            zetaI, ifelse(zetaI > calpha, ">", "<="), calpha,
            ifelse(zetaI > calpha, "REJECTED", "not rejected")))

UE    <- S2
NAIVE <- m * S2 / (m + 2)
RIE   <- (m * S2 + TI) / (m + q)
RIEa  <- if (A > 0) (m * S2 + TI) / (m + A) else UE
ISE   <- min(m * S2 / (m + 2), (m * S2 + TI) / (m + q + 2))
ICM   <- (m * S2 + TI) / m
tab <- c(UE = UE, NAIVE = NAIVE, RIE = RIE, RIEa = RIEa, ISE = ISE, ICM = ICM)
cat("\nEstimates of sigma_e^2:\n"); print(round(tab, 4))

## ---------------------------------------------------------------------
## 5.  Figure 5: OLS vs inequality-restricted coefficients (no intercept)
## ---------------------------------------------------------------------
sel <- nm[-1]
pdf("fig_realdata_R.pdf", width = 7, height = 4.5)
M <- rbind(OLS = bhat[sel], Restricted = btil[sel])
bp <- barplot(M, beside = TRUE, names.arg = toupper(sel),
              col = c("#4C72B0", "#C44E52"), border = "black",
              ylab = "Coefficient (effect on median value, $1000s)",
              main = "Boston housing: OLS vs. inequality-restricted fit")
abline(h = 0)
legend("bottomright", c("OLS (unconstrained)", "Inequality-restricted"),
       fill = c("#4C72B0", "#C44E52"), bty = "n")
dev.off()
cat("\nFigure written: fig_realdata_R.pdf\nDone.\n")
