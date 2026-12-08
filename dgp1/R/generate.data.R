## =============================================================================
## generate.data.R
## Single-stage special case of the cascading-missingness DGP (DGP 2).
## Same clusters, baseline covariates, risk model, screening model and outcome
## covariates as DGP 2, but:
##   - no post-randomization covariate L,
##   - no outcome-measurement step (Delta2): Y2 is fully observed,
##   - PrEP uptake requires screening, so Y2 = 0 for everyone unscreened.
## Only Y1 is missing (when Delta = 0); it is coded 0 in the data and must be set to NA before imputation.
##
## 
## =============================================================================

get_full_data <- function(dgp, J = 50, N_mean = 200, N_sd = 10,
                          b0 = -1, bA = 1.5, verbose = FALSE) {
  
  N_j <- round(rnorm(J, N_mean, N_sd))
  
  full_data <- do.call(rbind, lapply(1:J, function(j)
    generate_cluster(dgp, N = N_j[j], j = j, verbose = verbose, b0 = b0, bA = bA)))
  
  ## randomize at cluster level (J/2 per arm)
  X <- data.frame(id = 1:J, A = sample(c(rep(1, J / 2), rep(0, J / 2))))
  full_data$A <- X$A[match(full_data$id, X$id)]
  
  ## observed screening and risk status
  ## Y1 is coded 0 (not NA) for the unscreened so that Stage 1 TMLE runs;
  ## set Y1 to NA where Delta == 0 before multiple imputation.
  full_data$Delta <- ifelse(full_data$A == 1, full_data$Delta_1, full_data$Delta_0)
  full_data$Y1    <- full_data$Y1_star * full_data$Delta
  
  ## observed outcome: fully observed (0 for the unscreened by construction)
  full_data$Y2 <- ifelse(full_data$A == 1, full_data$Y2_1, full_data$Y2_0)
  
  full_data
}


generate_cluster <- function(dgp, N, j, verbose = FALSE, b0 = -1, bA = 1.5) {
  
  ## ---- cluster-level: same as DGP 2 ----
  UE1 <- rep(runif(1, -1, 1), N)
  UE2 <- rep(runif(1, -1, 1), N)
  E1  <- rep(rnorm(1, UE1, 0.5), N)
  E2  <- rep(rnorm(1, UE2, 0.5), N)
  
  ## ---- individual baseline covariates: same as DGP 2 (depend on E) ----
  W1 <- rnorm(N, 0.3 * E1, 0.5)
  W2 <- rnorm(N, 0.2 * E2, 0.5)
  W3 <- rbinom(N, 1, plogis(0.3 * E1 - 0.2 * E2))
  
  ## ---- focus-population membership: same as DGP 2 ----
  pY1_star <- plogis(0.5 + W1 + W2 - W3 + 0.25 * E1 + 0.25 * E2)
  Y1_star  <- as.numeric(runif(N) < pY1_star)
  
  ## ---- screening: same model as DGP 2 ----
  UDelta  <- runif(N)
  Delta_1 <- get_delta(dgp, A = 1, E1, E2, W1, W2, W3, UE1, UE2, UDelta, b0 = b0, bA = bA)
  Delta_0 <- get_delta(dgp, A = 0, E1, E2, W1, W2, W3, UE1, UE2, UDelta, b0 = b0, bA = bA)
  
  ## ---- outcome: DGP 2 outcome covariates without L; requires screening ----
  UY2  <- runif(N)
  Y2_1 <- get_Y2(dgp, A = 1, W1, W2, W3, E1, E2, Y1_star = Y1_star, Delta = Delta_1, UY2 = UY2)
  Y2_0 <- get_Y2(dgp, A = 0, W1, W2, W3, E1, E2, Y1_star = Y1_star, Delta = Delta_0, UY2 = UY2)
  
  data.frame(id = j, n = N, E1 = E1, E2 = E2, W1 = W1, W2 = W2, W3 = W3,
             Delta_1 = Delta_1, Delta_0 = Delta_0,
             Y1_star = Y1_star, Y2_1 = Y2_1, Y2_0 = Y2_0)
}


## Screening: identical to DGP 2
get_delta <- function(dgp, A, E1, E2, W1, W2, W3, UE1, UE2, UDelta,
                      b0 = -1, bA = 1.5, verbose = FALSE) {
  if (dgp == "main") {
    p <- plogis(b0 + bA * A + 0.5 * W1 + 0.4 * W2 -
                  0.4 * A * W3 + 0.4 * (1 - A) * W3 + 0.1 * UE1 + 0.1 * UE2)
  } else {
    p <- plogis(b0 + 0.5 * W1 + 0.4 * W2 + 0.1 * UE1 + 0.1 * UE2)
  }
  if (verbose) { print(summary(p)) }
  as.numeric(UDelta < p)
}


## Outcome: DGP 2's Y2* covariates with the L terms removed.
## bY2A = direct effect of A on uptake among the screened and at risk.
## Uptake requires being at risk AND screened.
get_Y2 <- function(dgp, A, W1, W2, W3, E1, E2, Y1_star, Delta, UY2,
                   bY2A = 0.1, verbose = FALSE) {
  if (dgp == "main") {
    pY2 <- plogis(0.2 + bY2A * A + 1 * W1 + 0.5 * W2 + 0.6 * W3 - 0.2 * E1 + 0.2 * E2)
  } else {
    pY2 <- plogis(0.2 + 1 * W1 + 0.5 * W2 + 0.6 * W3 - 0.2 * E1 + 0.2 * E2)
  }
  if (verbose) { print(summary(pY2)) }
  ifelse(Y1_star == 1 & Delta == 1, as.numeric(UY2 < pY2), 0)
}


## Truth: unchanged in form (estimand P(Y2(a) = 1 | Y1* = 1))
get_truth <- function(dgp, J, N_mean = 200, N_sd = 10, b0 = -1, bA = 1.5, verbose = FALSE) {
  full_data <- get_full_data(dgp, J = J, N_mean = N_mean, N_sd = N_sd, b0 = b0, bA = bA)
  elig <- full_data[full_data$Y1_star == 1, ]
  
  i1 <- mean(elig$Y2_1); i0 <- mean(elig$Y2_0)
  cl <- aggregate(cbind(Y2_1, Y2_0) ~ id, data = elig, FUN = mean)
  EYc_1 <- mean(cl$Y2_1); EYc_0 <- mean(cl$Y2_0)
  
  data.frame(int.ind = i1, con.ind = i0, RD.ind = i1 - i0, RR.ind = i1 / i0,
             int.clust = EYc_1, con.clust = EYc_0,
             RD.clust = EYc_1 - EYc_0, RR.clust = EYc_1 / EYc_0,
             k0 = sd(cl$Y2_0) / mean(cl$Y2_0), k1 = sd(cl$Y2_1) / mean(cl$Y2_1))
}


## Regenerate until every cluster has at least min_obs screened individuals
gen_data_until_valid <- function(dgp, J, N_mean, N_sd, min_obs = 5, max_tries = 100,
                                 verbose = FALSE, b0 = -1, bA = 1.5) {
  for (b in 1:max_tries) {
    O   <- get_full_data(dgp, J = J, N_mean = N_mean, N_sd = N_sd, b0 = b0, bA = bA)
    tab <- aggregate(Delta ~ id, data = O, FUN = sum)
    if (all(tab$Delta >= min_obs)) {
      attr(O, "n_tries") <- b
      return(O)
    }
  }
  stop("Could not generate a dataset with enough screened individuals per cluster.")
}

