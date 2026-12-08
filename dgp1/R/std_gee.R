
## -----------------------------------------------------------------------------
## MRStdCRT_fit_all(): RD, RR and log RR at both levels from ONE jackknife
## -----------------------------------------------------------------------------
## A new helper; MRStdCRT_point() and MRStdCRT_fit() are NOT modified.
## It does what MRStdCRT_fit() does (one MRStdCRT_point() call on the full data
## plus one per left-out cluster, jack = 1 SE, t(m-1) CIs and p-values), but it
## keeps the four arm means (m1c, m0c, m1i, m0i) from every jackknife replicate
## and computes every contrast from them. RD and RR therefore come from the
## same 1 + J GEE fits instead of two separate MRStdCRT_fit() calls.
## `scale` in MRStdCRT_point() only affects elements 1:3 of its output; the
## means (elements 4:7) are the same for any scale.
MRStdCRT_fit_all <- function(formula, data, cluster, trt, trtprob,
                             method = "GEE", family = binomial(link = "logit"),
                             corstr = "exchangeable", alpha = 0.05) {
  
  get_means <- function(d, p) {
    MRStdCRT_point(formula, d, cluster, trt, p, family, corstr, method, scale = "RD")[[3]][4:7]
  }
  contrasts <- function(x) {
    x <- unname(x)                               # m1c, m0c, m1i, m0i
    c(mu1_clust = x[1], mu0_clust = x[2], mu1_indiv = x[3], mu0_indiv = x[4],
      RD_clust  = x[1] - x[2],      RD_indiv  = x[3] - x[4],
      RR_clust  = x[1] / x[2],      RR_indiv  = x[3] / x[4],
      lRR_clust = log(x[1] / x[2]), lRR_indiv = log(x[3] / x[4]))
  }
  
  ## full-data estimate
  full <- get_means(data, trtprob)
  
  ## leave-one-cluster-out jackknife (same loop as MRStdCRT_fit)
  cluster_names <- sort(unique(data[[cluster]]))
  m <- length(cluster_names)
  jack <- t(vapply(cluster_names, function(i) {
    keep <- data[[cluster]] != i
    get_means(droplevels(data[keep, , drop = FALSE]), trtprob[keep])
  }, numeric(4)))
  
  est <- contrasts(full)
  jk  <- t(apply(jack, 1, contrasts))
  se  <- sqrt(apply(jk, 2, var) * (m - 1)^2 / m)        # jack = 1 in MRStdCRT_fit
  thres <- qt(1 - alpha / 2, df = m - 1)
  
  data.frame(estimand = names(est),
             Estimate = unname(est),
             SE       = unname(se),
             CI.lo    = unname(est - thres * se),
             CI.hi    = unname(est + thres * se),
             pval     = unname(2 * pt(abs(est / se), df = m - 1, lower.tail = FALSE)),
             m        = m,
             row.names = NULL)
}

## -----------------------------------------------------------------------------
## run_gee_std_both(): run standardized GEE both levels from one call
## -----------------------------------------------------------------------------
## Same data prep, SAME trtprob calculation, same formula and GEE settings as
## run_gee_std(). Uses MRStdCRT_fit_all() instead of two MRStdCRT_fit() calls.
## Returns list(indiv = one wide row, clust = one wide row) with blocks
## RD_*, RR_*, mu1_*, mu0_*, lRR_* and the same columns as run_gee_std().
run_gee_std_both <- function(O, psi) {
  
  needed <- c("RD_clust","RD_indiv","RR_clust","RR_indiv",
              "mu1_clust","mu1_indiv","mu0_clust","mu0_indiv")
  missing <- setdiff(needed, names(psi))
  if (length(missing)) {
    stop("psi is missing required entries: ", paste(missing, collapse = ", "))
  }
  
  # --- data prep (unchanged from run_gee_std) ---
  data_std <- O[O$Y1 == 1, ]
  data_std_prob <- data_std %>%
    group_by(id) %>% mutate(first_trt = first(A)) %>% ungroup() %>%
    mutate(prob_A_1 = mean(first_trt == 1, na.rm = TRUE),
           prob_A_0 = mean(first_trt == 0, na.rm = TRUE)) %>%
    mutate(assigned_value = ifelse(A == 1, prob_A_1, prob_A_0))
  prob <- data_std_prob$assigned_value
  data_std$cluster <- data_std$id
  
  # --- one fit + one jackknife for everything ---
  fit <- MRStdCRT_fit_all(formula = Y2 ~ A + W1 + W2 + W3 + E1 + E2 + n,
                          data    = data_std,
                          cluster = "cluster",
                          trt     = "A",
                          trtprob = prob,
                          method  = "GEE",
                          family  = binomial(link = "logit"),
                          corstr  = "exchangeable")
  
  # --- same columns as pull_row() in run_gee_std ---
  pull_row <- function(name, target) {
    e <- fit[fit$estimand == name, ]
    data.frame(
      est    = e$Estimate,
      CI.lo  = e$CI.lo,
      CI.hi  = e$CI.hi,
      se     = e$SE,
      var    = e$SE^2,
      pval   = e$pval,
      bias   = e$Estimate - target,
      cover  = as.numeric(e$CI.lo <= target & target <= e$CI.hi),
      reject = as.numeric(e$pval < 0.05)
    )
  }
  prefix <- function(df, p) setNames(df, paste0(p, "_", names(df)))
  
  one_level <- function(suffix) {
    cbind(
      prefix(pull_row(paste0("RD_",  suffix), psi[[paste0("RD_",  suffix)]]), "RD"),
      prefix(pull_row(paste0("RR_",  suffix), psi[[paste0("RR_",  suffix)]]), "RR"),
      prefix(pull_row(paste0("mu1_", suffix), psi[[paste0("mu1_", suffix)]]), "mu1"),
      prefix(pull_row(paste0("mu0_", suffix), psi[[paste0("mu0_", suffix)]]), "mu0"),
      prefix(pull_row(paste0("lRR_", suffix), log(psi[[paste0("RR_", suffix)]])), "lRR")
    )
  }
  
  list(indiv = one_level("indiv"), clust = one_level("clust"))
}

## Pool one estimand block (e.g. all "RD_*" columns) with Rubin's rules.
pool_block <- function(res_imp, prefix, true_est, estimand_label) {
  cols  <- grep(paste0("^", prefix, "_"), names(res_imp), value = TRUE)
  block <- res_imp[, c("imp", cols)]
  names(block) <- sub(paste0("^", prefix, "_"), "", names(block))
  out <- pool_rubin(block, true_est = true_est)
  data.frame(estimand = estimand_label,
             est = out$est, se = out$se, CI.lo = out$CI.lo, CI.hi = out$CI.hi,
             pval = out$pval, bias = out$bias,
             cover = as.numeric(out$cover), reject = as.numeric(out$reject))
}
