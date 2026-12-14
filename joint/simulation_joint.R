# -------------------------------
# Libraries
# -------------------------------

library(optparse)
library(pracma)
library(survival)
library(nhppp)
library(parallel)


RNGkind("L'Ecuyer-CMRG")


source("func_rcpp.R")


# -------------------------------
# Options
# -------------------------------

c <- 5 # follow-up time
m <- 1000 # sample size

## allow one to input parameter values through command lines
option_list <- list(
  make_option(c("-a", "--alpha1"), type = "character", default = "0.1", action = "store",
              help = "Baseline constant hazard for the failure process"),
  make_option(c("-b", "--beta1"), type = "character", default = "log(1.8), log(1.5)", action = "store",
              help = "Comma-separated list of beta1 values (e.g., '1,2,3')"),
  make_option(c("-l", "--lam0"), type = "numeric", default = 1.5, action = "store", 
              help = "Baseline constant rate for the visit process"),
  make_option(c("-B", "--beta2"), type = "character", default = "log(1.4), log(1.2), log(3)", action = "store", 
              help = "Comma-separated list of beta2 values"),
  make_option(c("-p", "--phi1"), type = "numeric", default = 0.7, action = "store", 
              help = "Sensitivity"),
  make_option(c("-P", "--phi0"), type = "numeric", default = 0.7, action = "store", 
              help = "Specificity"),
  make_option(c("-k", "--piece"), type = "integer", default = 1, action = "store", 
              help = "Number of pieces for the piecewise-constant baseline functions of both processes"),
  make_option(c("-n", "--node"), type = "integer", default = 10, action = "store", 
              help = "Number of nodes for Gauss-Legendre quadrature"),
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

## extract true parameter values for data generation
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


## PWC true parameters
K1 <- K2 <- opt$piece

alpha1.true <- rep(h0.true, K1)
alpha2.true <- rep(lam0.true, K2)
theta1.pwc.true <- c(alpha1.true, beta1.true)
theta2.pwc.true <- c(alpha2.true, beta2.true)
theta.pwc.true <- c(theta1.pwc.true, theta2.pwc.true)


## A function to transform theta.pwc to theta.pwc.t (to the scale of whole real line)
trans <- function(theta.pwc) {
  alpha1 <- theta.pwc[1:K1]
  beta1 <- theta.pwc[(K1+1):(K1+p1)]
  alpha2 <- theta.pwc[(K1+p1+1):(K1+K2+p1)]
  beta2 <- tail(theta.pwc, -(K1+K2+p1))
  theta.pwc.t <- c(log(alpha1), beta1, log(alpha2), beta2)
  return(theta.pwc.t)
}

## A function to transform theta.pwc.t back to theta.pwc
transback <- function(theta.pwc.t) {
  alpha1.t <- theta.pwc.t[1:K1]
  beta1.t <- theta.pwc.t[(K1+1):(K1+p1)]
  alpha2.t <- theta.pwc.t[(K1+p1+1):(K1+K2+p1)]
  beta2.t <- tail(theta.pwc.t, -(K1+K2+p1))
  theta.pwc <- c(exp(alpha1.t), beta1.t, exp(alpha2.t), beta2.t)
  return(theta.pwc)
}

theta.pwc.t.true <- trans(theta.pwc.true)
names(theta.pwc.t.true) <- c(paste("h", 1:K1, ".t", sep=""), paste("beta1", 1:p1, sep=""), 
                             paste("lam", 1:K2, ".t", sep=""), paste("beta2", 1:(p2-1), sep=""), "beta2.time")
theta1.pwc.t.true <- theta.pwc.t.true[1:(K1+p1)]
theta2.pwc.t.true <- theta.pwc.t.true[(K1+p1+1):length(theta.pwc.t.true)]




# -------------------------------
# Data generation functions
# -------------------------------

## A function to generate one sample of the failure time T from an exponential PH model
rT <- function(h0, beta1, z1) {
  rate <- h0 * exp(sum(z1 * beta1))
  return(rexp(n=1, rate=rate))
}

## A function to generate one sample of visit times V_ij
rV <- function(lam0, beta2, z2, t) {
  beta2.cov <- head(beta2, -1); beta2.time <- tail(beta2, 1)
  lam.pre <- lam0 * exp(sum(z2 * beta2.cov))
  lam.post <- lam.pre * exp(beta2.time)
  visits <- draw_sc_step(c(lam.pre, lam.post), c(0, t, max(40, t+2*c)))
  if (length(visits) == 0) return(numeric(0))
  first <- visits[1]
  if (tail(visits, 1) < first + c) {cat("warning: observation period shorter than", c, "years \n")}
  keep <- visits[visits <= first + c]
  return(keep)
}

## A function to generate one sample of error-prone test results R_ij 
rR <- function(phi, delta) {
  phi1 <- phi[1]; phi0 <- phi[2]
  prob <- ifelse(delta == 1, phi1, 1 - phi0)
  return(rbinom(n=length(prob), size=1, prob=prob))
}

## A function to generate one observation
generate.one.obs <- function(theta, phi) {
  h0 <- theta[1]; beta1 <- theta[2:(p1+1)]
  lam0 <- theta[p1+2]; beta2 <- tail(theta, -(p1+2))
  x1 <- rbinom(n=1, size=1, prob=0.5)
  x2 <- rnorm(n=1)
  z1 <- c(x1, x2)
  z2 <- c(x1, x2)
  t <- rT(h0=h0, beta1=beta1, z1=z1)
  v <- rV(lam0=lam0, beta2=beta2, z2=z2, t=t)
  delta <- as.numeric(t <= v)
  r <- rR(phi=phi, delta=delta)
  index <- if (any(r == 1)) min(which(r == 1)) else length(v)
  return(list(X1=x1, X2=x2, Z1=z1, Z2=z2, T=t,
              N.keep=index, V.keep=v[1:index], R.keep=r[1:index], Delta.keep=delta[1:index],
              N.visit=length(v), V.visit=v,
              N=length(v), V=v, R=r, Delta=delta))
}

## A function to generate a sample of m observations
generate.one.sim <- function(theta, phi) {
  data.fit <- replicate(m, generate.one.obs(theta=theta, phi=phi), simplify=FALSE)
  return(data.fit)
}



# -------------------------------
# Likelihood functions (vectorized)
# -------------------------------

## hazard, cumulative hazard, survival and density functions for the failure process
h0 <- function(t, alpha1, b1) {
  index <- min(which(t <= b1))-1
  return(alpha1[index])
}

h <- function(t, z1, theta1.pwc, b1) {
  alpha1 <- theta1.pwc[1:K1]; beta1 <- tail(theta1.pwc, -K1)
  return(as.numeric(h0(t=t, alpha1=alpha1, b1)*exp(sum(z1*beta1))))
}

H <- function(t, z1, theta1.pwc, b1) {
  alpha1 <- theta1.pwc[1:K1]; beta1 <- tail(theta1.pwc, -K1)
  index <- which(t <= b1)
  points <- b1
  points[index] <- t
  d1 <- diff(points)
  return(as.numeric(sum(alpha1*d1)*exp(sum(z1*beta1))))
}

S <- function(t, z1, theta1.pwc, b1) {
  return(exp(-H(t=t, z1=z1, theta1.pwc=theta1.pwc, b1=b1)))
}

f <- function(t, z1, theta1.pwc, b1) {
  return(h(t=t, z1=z1, theta1.pwc=theta1.pwc, b1=b1)*S(t=t, z1=z1, theta1.pwc=theta1.pwc, b1=b1))
}


## instantaneous rate and cumulative rate functions for the visit process
lam0 <- function(s, alpha2, b2) {
  index <- min(which(s <= b2))-1
  return(alpha2[index])
}

lam <- function(s, z2, t, theta2.pwc, b2) {
  alpha2 <- theta2.pwc[1:K2]; beta2.cov <- theta2.pwc[(K2+1):(K2+p2-1)]; beta2.time <- tail(theta2.pwc, 1)
  lam.pre <- lam0(s=s, alpha2=alpha2, b2=b2) * exp(sum(z2 * beta2.cov))
  if (s >= t) {return(as.numeric(lam.pre * exp(beta2.time)))}
  return(as.numeric(lam.pre))
}

Lam0 <- function(s, alpha2, b2) {
  index <- which(s <= b2)
  points <- b2
  points[index] <- s
  d1 <- diff(points)
  return(as.numeric(sum(alpha2*d1)))
}

Lam <- function(s, z2, t, theta2.pwc, b2) {
  alpha2 <- theta2.pwc[1:K2]; beta2.cov <- theta2.pwc[(K2+1):(K2+p2-1)]; beta2.time <- tail(theta2.pwc, 1)
  Lam0.s <- Lam0(s=s, alpha2=alpha2, b2=b2)
  if (s <= t) {
    term1 <- Lam0.s
  } else {
    Lam0.t <- Lam0(s=t, alpha2=alpha2, b2=b2)
    term1 <- Lam0.t + (Lam0.s-Lam0.t)*exp(beta2.time)
  }
  term2 <- exp(sum(z2 * beta2.cov))
  return(as.numeric(term1*term2))
}


## A function to calculate the complete data likelihood for one observation in the data.fit
## R fallback/reference version; the default L.com.one comes from func_rcpp.R.
L.com.one.R <- function(t.vec, obs, theta.pwc, phi, b1, b2) {
  z1 <- obs$Z1; z2 <- obs$Z2; v <- obs$V.keep; r <- obs$R.keep
  v.visit <- if (!is.null(obs$V.visit)) obs$V.visit else obs$V
  theta1.pwc <- theta.pwc[1:(K1+p1)]; theta2.pwc <- tail(theta.pwc, -(K1+p1))
  phi1 <- phi[1]; phi0 <- phi[2]
  w <- head(v.visit, 1) + c
  sapply(t.vec, function(t) {
    term1 <- f(t=t, z1=z1, theta1.pwc=theta1.pwc, b1=b1)
    delta <- as.numeric(t <= v)
    term2 <- prod(((phi1^delta * (1-phi0)^(1-delta))^r) * (((1-phi1)^delta * phi0^(1-delta))^(1-r)))
    term3 <- exp(-Lam(s=w, z2=z2, t=t, theta2.pwc=theta2.pwc, b2=b2))
    term3 <- term3 * prod(sapply(v.visit, function(s) lam(s=s, z2=z2, t=t, theta2.pwc=theta2.pwc, b2=b2)))
    term1*term2*term3
  })
}




## A map function: given a,b, returns nodes and weights on [a,b]
n_leg <- opt$node 
gl_base <- gaussLegendre(n_leg, -1, 1)  # nodes and weights on [-1,1]
map_legendre <- function(a, b) {
  mid <- (a + b) / 2
  half <- (b - a) / 2
  x <- mid + half * gl_base$x
  w <- half * gl_base$w
  list(x = x, w = w)
}


## A function to calculate the integral of func on the interval vec piece-by-piece using Gaussian Legendre quadrature
leg.cal <- function(vec, func) {
  a <- vec[-length(vec)]; b <- vec[-1]
  mid  <- (a + b) / 2
  half <- (b - a) / 2
  x <- as.vector(outer(mid, rep(1, n_leg)) + outer(half, gl_base$x))
  w <- as.vector(outer(half, gl_base$w))
  sum(w * func(x))
}

## A function to calculate the observed data log-likelihood for one observation in the data.fit
l.obs.one.R <- function(obs, theta.pwc, phi, b1, b2) {
  z1 <- obs$Z1; z2 <- obs$Z2; v <- obs$V.keep; r <- obs$R.keep
  v.visit <- if (!is.null(obs$V.visit)) obs$V.visit else obs$V
  theta1.pwc <- theta.pwc[1:(K1+p1)]; theta2.pwc <- tail(theta.pwc, -(K1+p1))
  phi1 <- phi[1]; phi0 <- phi[2]
  w <- head(v.visit, 1) + c
  
  points <- sort(unique(c(0, v.visit, w)))
  func.leg <- function(t) L.com.one.R(t.vec=t, obs=obs, theta.pwc=theta.pwc, phi=phi, b1=b1, b2=b2)
  previous <- leg.cal(vec=points, func=func.leg)
  
  term1 <- S(t=w, z1=z1, theta1.pwc=theta1.pwc, b1=b1)
  delta <- rep(0, length(v))
  term2 <- prod(((phi1^delta * (1-phi0)^(1-delta))^r) * (((1-phi1)^delta * phi0^(1-delta))^(1-r)))
  term3 <- exp(-Lam(s=w, z2=z2, t=w+1, theta2.pwc=theta2.pwc, b2=b2))
  term3 <- term3 * prod(sapply(v.visit, function(s) lam(s=s, z2=z2, t=w+1, theta2.pwc=theta2.pwc, b2=b2)))
  tail <- term1*term2*term3
  return(log(previous + tail + 1e-300))
}

## A function to calculate the overall observed data log-likelihood for data.fit
## R fallback/reference version; the default l.obs comes from func_rcpp.R.
l.obs.R <- function(theta.pwc, phi, data.fit, b1, b2) {
  return(sum(sapply(data.fit, l.obs.one.R, theta.pwc=theta.pwc, phi=phi, b1=b1, b2=b2)))
}


## A function to calculate the observed data log-likelihood given theta.t (the transformed theta)
# theta.t is the transformed theta, where the function maps each element of theta into the real line
l.t.obs <- function(theta.pwc.t, phi, data.fit, b1, b2) {
  theta.pwc <- transback(theta.pwc.t)
  return(l.obs(theta.pwc=theta.pwc, phi=phi, data.fit=data.fit, b1=b1, b2=b2))
}




# -------------------------------
# Simulation functions
# -------------------------------

safe_se_from_hessian <- function(I, max_ridge = 1e-2) {
  if (is.null(I) || any(!is.finite(I))) return(rep(NA_real_, nrow(I)))
  p <- nrow(I)
  if (ncol(I) != p) return(rep(NA_real_, p))
  
  lam <- 0
  while (lam <= max_ridge) {
    I2 <- I + diag(lam, p)
    vc <- tryCatch(chol2inv(chol(I2)), error = function(e) NULL)
    if (!is.null(vc)) return(sqrt(pmax(0, diag(vc))))
    lam <- if (lam == 0) 1e-8 else lam * 10
  }
  rep(NA_real_, p)
}

## A function to get one(i th) simulation result from the corresponding data
get.ith.sim <- function(i) {
  set.seed(i)
  data.fit <- generate.one.sim(theta=theta.true, phi=phi)
  
  time.true <- vapply(data.fit, function(obs) obs$T, numeric(1)) # unobserved true failure times
  time.obs <- sapply(data.fit, function(obs) max(obs$V.keep)) # last tested visit times
  first.visits <- sapply(data.fit, function(obs) min(obs$V.visit)) # first visit times
  status.obs <- sapply(data.fit, function(obs) tail(obs$R.keep, 1)) # observed failure status at the last visit
  status.true <- as.numeric(time.true <= time.obs) # true failure status at the last visits
  nvisits <- vapply(data.fit, function(obs) obs$N.visit, numeric(1))
  visit.times <- unlist(sapply(data.fit, function(obs) obs$V.visit))
  X1 <- vapply(data.fit, function(obs) obs$X1, numeric(1))
  X2 <- vapply(data.fit, function(obs) obs$X2, numeric(1))
  b1 <- quantile(time.obs, seq(0, 1, length.out=K1+1)); b1[1] <- 0; b1[K1+1] <- Inf
  b2 <- quantile(visit.times, seq(0, 1, length.out=K2+1)); b2[1] <- 0; b2[K2+1] <- Inf
  
  # naive survival analysis using time to the first diagnosis with a positive result
  cox.fit <- coxph(Surv(time.obs, status.obs) ~ X1 + X2)
  initial1 <- c(rep(log(1/mean(time.obs)), K1), cox.fit$coefficients)
  
  # naive poisson regression to obtain an estimate of theta2
  pois.fit <- glm(nvisits ~ X1 + X2 + as.numeric(time.obs <= median(time.obs)), 
                  offset=log(time.obs), family=poisson)
  initial2 <- c(rep(pois.fit$coefficients[1], K2), tail(pois.fit$coefficients, -1))
  initial <- c(initial1, initial2)
  
  # run optimization (nlm) with error protection
  mle <- tryCatch({
    nlm(function(theta.pwc.t) {-l.t.obs(theta.pwc.t, phi=phi, data.fit=data.fit, b1=b1, b2=b2)},
        initial, fscale=1000, hessian=TRUE, iterlim=200, print.level=0)
  }, error = function(e) return(NULL))
  
  if (is.null(mle) || is.null(mle$estimate)) {
    return(list(i = i, est = rep(NA, length(theta.pwc.t.true)), se = rep(NA, length(theta.pwc.t.true))))
  }
  
  est <- mle$estimate
  I <- mle$hessian # observed information matrix
  se <- safe_se_from_hessian(I) # try invert Hessian safely
  cat(i, "th simulation done \n")
  # return all transformed parameters for Study 1
  list(i = i, est = est, se = se)
}




# -------------------------------
# Parallel simulations & save results
# -------------------------------

start <- Sys.time()
seed.start <- opt$startseed
seed.end <- opt$endseed
n.cores <- opt$ncores
nsim <- seed.end - seed.start + 1  # number of simulations

text.name <- paste(paste("NoTrun_Piece", opt$piece, "Case", opt$case, "Node", opt$node, "Seed", seed.start, seed.end, sep = "_"), ".txt", sep = "")
rds.name <- paste(paste("NoTrun_Piece", opt$piece, "Case", opt$case, "Node", opt$node, "Seed", seed.start, seed.end, sep = "_"), ".rds", sep = "")

sink(text.name)
cat("R version:\n"); print(R.version); cat("\n\n")
cat("Using", n.cores, "cores\n")
cat("\n \n \n \n########################### Running", nsim, "Simulations... ########################### \n \n \n \n \n")


## run simulations in parallel
seeds <- seed.start:seed.end
res <- mclapply(seeds, function(i) {get.ith.sim(i=i)},
                mc.cores = n.cores)

## save raw results
saveRDS(res, file = rds.name)
# res <- readRDS(rds.name)


## extract results safely
valid_i <- sapply(res, function(x) tryCatch(x$i, error = function(e) NA))
theta_len <- length(res[[1]]$est)
theta.t.hat <- t(sapply(res, function(x) tryCatch(x$est, error = function(e) rep(NA, theta_len))))
se.t.hat <- t(sapply(res, function(x) tryCatch(x$se, error = function(e) rep(NA, theta_len))))
colnames(theta.t.hat) <- colnames(se.t.hat) <- names(theta.pwc.t.true)

## filter out bad runs
ok_idx <- which(apply(theta.t.hat, 1, function(row) all(!is.na(row))) &
                  apply(se.t.hat, 1, function(row) all(!is.na(row))))
theta.t.hat <- theta.t.hat[ok_idx, , drop = FALSE]
se.t.hat <- se.t.hat[ok_idx, , drop = FALSE]
seed <- valid_i[ok_idx]
nsim.ok <- length(seed)

## calculate 95 coverage rates etc. (guard against zero nsim.ok)
if (nsim.ok > 0) {
  lower.t <- theta.t.hat - 1.96 * se.t.hat
  upper.t <- theta.t.hat + 1.96 * se.t.hat
  m.t.true <- matrix(rep(theta.pwc.t.true, nsim.ok), nsim.ok, byrow = TRUE)
  coverage.t <- colSums(m.t.true >= lower.t & m.t.true <= upper.t) / nsim.ok
} else {
  coverage.t <- rep(NA, length(theta.pwc.t.true))
}


end <- Sys.time()
time <- end-start # running time


## write results to file
cat("\nSimulation finished.\n")
cat("Number of successful runs:", nsim.ok, "out of", nsim, "\n\n")


cat("\n \n \n \n########################### Simulation Results ########################### \n \n \n \n")
cat("\nEstimates for theta.t: \n")
print(cbind(seed, theta.t.hat))
cat("\nEstimates for se(theta.t.hat), based on the Hessian: \n")
print(cbind(seed, se.t.hat))


cat("\n \n \n \n########################### Summary Results ########################### \n \n \n \n")
cat("\nTrue theta.t: \n"); print(theta.pwc.t.true)
theta.t.est <- colMeans(theta.t.hat)
cat("\nAverages of estimates for theta.t:\n"); print(theta.t.est)
cat("\nEmpirical biases (est - true):\n"); print(theta.t.est-theta.pwc.t.true)
cat("\nRelative biases:\n"); print((theta.t.est-theta.pwc.t.true)/theta.pwc.t.true)

cat("\n \n \n \nEmpirical SEs of theta.t:\n"); print(sqrt(apply(theta.t.hat, 2, var)))
cat("\nAverages of estimated SEs:\n"); print(apply(se.t.hat, 2, mean))

cat("\n \n \n \nCoverage for theta.t based on ASEs: \n"); print(coverage.t)


cat("\n \n \n \n########################### Running time ########################### \n \n \n \n")
cat("\nTotal running time: \n"); print(time)


sink()
