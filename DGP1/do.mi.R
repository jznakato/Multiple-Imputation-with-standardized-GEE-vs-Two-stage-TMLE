############################################################
## 1. HELPER: BUILD PREDICTOR MATRIX / METHOD VECTOR

# Builds the predictor matrix and imputation methods for a `mice` call, so
# that only the missing binary outcome Y1 is imputed with a two-level
# (random-intercept) logistic model that accounts for clustering.
#
# Arguments:
#   dat           data frame with columns Y1, Y2, E1, E2, W1, W2, W3, A, id
#   time_ordered  TRUE  (default): Y1 is imputed from baseline covariates
#                        (E1, E2, W1-W3) and treatment A only, respecting the
#                        time order of measurements.
#                 FALSE: the downstream outcome Y2 is also used as a predictor
#                        (fully conditional specification, FCS).
#
# Details:
#   - "id" is coded -2 in the predictor matrix, which marks it as the cluster
#     identifier, so the model gets a cluster-level random intercept.
#   - Every other variable gets method "" and is not imputed.
#
# Returns:
#   A list with
#     $predmat  - square predictor matrix (rows = imputed vars, cols = predictors)
#     $impmeth  - named vector of imputation methods ("2l.binary" for Y1)
#
############################################################



make_mi_spec <- function(dat, time_ordered = TRUE) {
  vars    <- colnames(dat)
  predmat <- matrix(0, length(vars), length(vars), dimnames = list(vars, vars))
  
  predmat["Y1", c("E1", "E2", "W1", "W2", "W3", "A")] <- 1   # baseline + treatment
  if (!time_ordered) predmat["Y1", "Y2"] <- 1                # FCS: also the downstream outcome
  predmat["Y1", "id"] <- -2                                  # cluster random intercept
  
  impmeth <- setNames(rep("", length(vars)), vars)
  impmeth["Y1"] <- "2l.binary"
  
  list(predmat = predmat, impmeth = impmeth)
}
############################################################
## 2. HELPER: DO IMPUTATION
# Runs multiple imputation with mice using the spec from make_mi_spec().
# Returns a list of m completed datasets (from complete(imp, "all")).
# maxit = 1 is enough because Y1 is the only variable being imputed.
############################################################


do.imputation<-function(data,mi_spec,m=5,maxit=1){
  
  # Run MI
  imp <- mice::mice(
    data = data,  # better to keep as data.frame
    method = mi_spec$impmeth,
    predictorMatrix = mi_spec$predmat,
    maxit = maxit,
    m = m,
    printFlag = FALSE
  )
  
  ##returns list of m imputed datasets
  imp_datasets <- complete(imp, "all")
  
  return(imp_datasets)
}


############################################################
## 3. HELPER: RUBIN'S RULES FOR ONE MONTE CARLO REPLICATE
# Since we have m imputed completed datasets, we need to pool results via Rubin's rules to get one final
# estimate and standard errors for that
# Pools m per-imputation estimates with Rubin's rules (res_imp needs columns est and var).
# Returns the pooled estimate, SE, t-based CI, and p-value. For the simulation it also
# returns bias, CI coverage and rejection (compared against true_est), plus U_bar, B, T_var and df.
############################################################


pool_rubin <- function(res_imp, true_est, alpha = 0.05) {
  
  m <- nrow(res_imp)
  
  Q_bar <- mean(res_imp$est) ## mean point estimate
  U_bar <- mean(res_imp$var) ## intra cluster variance
  B <- var(res_imp$est) ## inter cluster variance
  
  T_var <- U_bar + (1 + 1 / m) * B ## total variance
  se_pool <- sqrt(T_var) ## pooled standard error
  
  
  ## get degrees of freedom for t-distribution
  if (is.na(B) || B < .Machine$double.eps) {
    df <- Inf
  } else {
    df <- (m - 1) * (1 + U_bar / ((1 + 1 / m) * B))^2
  }
  
  crit<-qt(0.025,df=df,lower.tail=F) 
  
  ci_lo <- Q_bar - crit * se_pool
  ci_hi <- Q_bar + crit * se_pool
  
  test_stat <- Q_bar / se_pool
  pval <- if (is.finite(df)) {
    2 * pt(abs(test_stat), df = df, lower.tail = FALSE)
  } else {
    2 * pnorm(abs(test_stat), lower.tail = FALSE)
  }
  
  
  data.frame(
    est    = Q_bar,
    se     = se_pool,
    CI.lo  = ci_lo,
    CI.hi  = ci_hi,
    pval   = pval,
    bias   = Q_bar - true_est,
    cover  = as.logical(ci_lo < true_est & true_est < ci_hi),
    reject = as.logical(pval < alpha),
    U_bar  = U_bar,
    B      = B,
    T_var  = T_var,
    df     = df
  )
}

