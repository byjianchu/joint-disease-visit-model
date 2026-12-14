# -------------------------------
# Libraries
# -------------------------------

library(optparse)
library(nhppp)
library(survival)
library(parallel)


RNGkind("L'Ecuyer-CMRG")


# -------------------------------
# Options
# -------------------------------

c <- 5 # follow-up time
m <- 1000 # sample size

option_list <- list(
  make_option(c("-a", "--alpha1"), type = "character", default = "0.1", action = "store",
              help = "Baseline constant hazard for the failure process"),
  make_option(c("-b", "--beta1"), type = "character", default = "log(1.8), log(1.5)", action = "store",
              help = "Comma-separated list of beta1 values"),
  make_option(c("-l", "--lam0"), type = "numeric", default = 1.5, action = "store",
              help = "Baseline constant rate for the visit process"),
  make_option(c("-B", "--beta2"), type = "character", default = "log(1.4), log(1.2), log(3)", action = "store",
              help = "Comma-separated list of beta2 values"),
  make_option(c("-p", "--phi1"), type = "numeric", default = 0.7, action = "store",
              help = "Sensitivity"),
  make_option(c("-P", "--phi0"), type = "numeric", default = 0.7, action = "store",
              help = "Specificity"),
  make_option(c("-k", "--piece"), type = "integer", default = 1, action = "store",
              help = "Number of pieces; kept for naming consistency"),
  make_option(c("-n", "--node"), type = "integer", default = 10, action = "store",
              help = "Number of quadrature nodes; kept for naming consistency"),
  make_option("--ncores", type = "integer",
              default = if (.Platform$OS.type == "windows") 1L else 5L,
              action = "store",
              help = "Number of cores for parallel computing"),
  make_option(c("-c", "--case"), type = "integer", default = 1, action = "store",
              help = "Case number"),
  make_option(c("-s", "--startseed"), type = "integer", default = 1, action = "store",
              help = "Starting seed"),
  make_option(c("-e", "--endseed"), type = "integer", default = 500, action = "store",
              help = "Ending seed")
)

opt <- parse_args(OptionParser(option_list = option_list))


# -------------------------------
# True parameters
# -------------------------------

h0.true <- unname(sapply(strsplit(opt$alpha1, ",")[[1]], function(x) eval(parse(text=x))))
beta1.true <- sapply(strsplit(opt$beta1, ",")[[1]], function(x) eval(parse(text=x)))
p1 <- length(beta1.true)
theta1.true <- c(h0.true, beta1.true)

lam0.true <- opt$lam0
beta2.true <- sapply(strsplit(opt$beta2, ",")[[1]], function(x) eval(parse(text=x)))
p2 <- length(beta2.true)
theta2.true <- c(lam0.true, beta2.true)

theta.true <- c(theta1.true, theta2.true)
phi <- c(opt$phi1, opt$phi0) # phi1: sensitivity; phi0: specificity


# -------------------------------
# Data generation functions
# -------------------------------

rT <- function(h0, beta1, z1) {
  rate <- h0 * exp(sum(z1 * beta1))
  rexp(n=1, rate=rate)
}

rV <- function(lam0, beta2, z2, t) {
  beta2.cov <- head(beta2, -1)
  beta2.time <- tail(beta2, 1)
  lam.pre <- lam0 * exp(sum(z2 * beta2.cov))
  lam.post <- lam.pre * exp(beta2.time)
  visits <- draw_sc_step(c(lam.pre, lam.post), c(0, t, max(40, t+2*c)))
  if (length(visits) == 0) return(numeric(0))
  first <- visits[1]
  if (tail(visits, 1) < first + c) {
    cat("warning: observation period shorter than", c, "years \n")
  }
  visits[visits <= first + c]
}

rR <- function(phi, delta) {
  phi1 <- phi[1]
  phi0 <- phi[2]
  prob <- phi1^delta * (1-phi0)^(1-delta)
  rbinom(n=length(prob), size=1, prob=prob)
}

generate.one.obs <- function(theta, phi) {
  h0 <- theta[1]
  beta1 <- theta[2:(p1+1)]
  lam0 <- theta[p1+2]
  beta2 <- tail(theta, -(p1+2))
  x1 <- rbinom(n=1, size=1, prob=0.5)
  x2 <- rnorm(n=1)
  z1 <- c(x1, x2)
  z2 <- c(x1, x2)
  t <- rT(h0=h0, beta1=beta1, z1=z1)
  v <- rV(lam0=lam0, beta2=beta2, z2=z2, t=t)
  delta <- as.numeric(t <= v)
  r <- rR(phi=phi, delta=delta)
  index <- if (any(r == 1)) min(which(r == 1)) else length(v)
  list(X1=x1, X2=x2, Z1=z1, Z2=z2, T=t, N.keep=index,
       V.keep=v[1:index], R.keep=r[1:index], Delta.keep=delta[1:index],
       N.visit=length(v), V.visit=v,
       N=length(v), V=v, R=r, Delta=delta)
}

generate.one.sim <- function(theta, phi) {
  replicate(m, generate.one.obs(theta=theta, phi=phi), simplify=FALSE)
}


# -------------------------------
# Cox fitting
# -------------------------------

get.ith.sim <- function(i) {
  set.seed(i)
  data.fit <- generate.one.sim(theta=theta.true, phi=phi)

  time.obs <- sapply(data.fit, function(obs) max(obs$V.keep))
  status.obs <- sapply(data.fit, function(obs) tail(obs$R.keep, 1))
  X1 <- vapply(data.fit, function(obs) obs$X1, numeric(1))
  X2 <- vapply(data.fit, function(obs) obs$X2, numeric(1))

  fit <- tryCatch({
    coxph(Surv(time.obs, status.obs) ~ X1 + X2)
  }, error = function(e) NULL)

  if (is.null(fit) || any(!is.finite(coef(fit)))) {
    return(list(i=i, est=rep(NA_real_, length(beta1.true)), se=rep(NA_real_, length(beta1.true))))
  }

  est <- as.numeric(coef(fit))
  se <- sqrt(diag(vcov(fit)))
  if (length(est) != length(beta1.true) || length(se) != length(beta1.true)) {
    return(list(i=i, est=rep(NA_real_, length(beta1.true)), se=rep(NA_real_, length(beta1.true))))
  }

  names(est) <- names(se) <- paste("beta1", 1:p1, sep="")
  cat(i, "th simulation done \n")
  list(i=i, est=est, se=se)
}


# -------------------------------
# Parallel simulations & save results
# -------------------------------

start <- Sys.time()
seed.start <- opt$startseed
seed.end <- opt$endseed
n.cores <- opt$ncores
nsim <- seed.end - seed.start + 1

text.name <- paste(paste("Cox_Piece", opt$piece, "Case", opt$case, "Seed", seed.start, seed.end, sep = "_"), ".txt", sep = "")
rds.name <- paste(paste("Cox_Piece", opt$piece, "Case", opt$case, "Seed", seed.start, seed.end, sep = "_"), ".rds", sep = "")

sink(text.name)
cat("R version:\n"); print(R.version); cat("\n\n")
cat("Using", n.cores, "cores\n")
cat("\n \n \n \n########################### Running", nsim, "Cox Simulations... ########################### \n \n \n \n \n")

seeds <- seed.start:seed.end
res <- mclapply(seeds, function(i) {get.ith.sim(i=i)}, mc.cores = n.cores)

saveRDS(res, file = rds.name)

valid_i <- sapply(res, function(x) tryCatch(x$i, error = function(e) NA))
theta_len <- length(res[[1]]$est)
beta1.hat <- t(sapply(res, function(x) tryCatch(x$est, error = function(e) rep(NA, theta_len))))
se.hat <- t(sapply(res, function(x) tryCatch(x$se, error = function(e) rep(NA, theta_len))))
colnames(beta1.hat) <- colnames(se.hat) <- paste("beta1", 1:p1, sep="")

ok_idx <- which(apply(beta1.hat, 1, function(row) all(!is.na(row))) &
                  apply(se.hat, 1, function(row) all(!is.na(row))))
beta1.hat <- beta1.hat[ok_idx, , drop = FALSE]
se.hat <- se.hat[ok_idx, , drop = FALSE]
seed <- valid_i[ok_idx]
nsim.ok <- length(seed)

if (nsim.ok > 0) {
  lower <- beta1.hat - 1.96 * se.hat
  upper <- beta1.hat + 1.96 * se.hat
  m.true <- matrix(rep(beta1.true, nsim.ok), nsim.ok, byrow = TRUE)
  coverage <- colSums(m.true >= lower & m.true <= upper) / nsim.ok
} else {
  coverage <- rep(NA_real_, length(beta1.true))
}

end <- Sys.time()
time <- end-start

cat("\nSimulation finished.\n")
cat("Number of successful runs:", nsim.ok, "out of", nsim, "\n\n")

cat("\n \n \n \n########################### Simulation Results ########################### \n \n \n \n")
cat("\nCox estimates for beta1: \n")
print(cbind(seed, beta1.hat))
cat("\nEstimated SEs for Cox beta1, based on coxph: \n")
print(cbind(seed, se.hat))

cat("\n \n \n \n########################### Summary Results ########################### \n \n \n \n")
cat("\nTrue beta1: \n"); print(beta1.true)
beta1.est <- colMeans(beta1.hat)
cat("\nAverages of Cox estimates for beta1:\n"); print(beta1.est)
cat("\nEmpirical biases (est - true):\n"); print(beta1.est-beta1.true)
cat("\nRelative biases:\n"); print((beta1.est-beta1.true)/beta1.true)

cat("\n \n \n \nEmpirical SEs of Cox beta1:\n"); print(sqrt(apply(beta1.hat, 2, var)))
cat("\nAverages of estimated SEs:\n"); print(apply(se.hat, 2, mean))

cat("\n \n \n \nCoverage for Cox beta1 based on ASEs: \n"); print(coverage)

cat("\n \n \n \n########################### Running time ########################### \n \n \n \n")
cat("\nTotal running time: \n"); print(time)

sink()
