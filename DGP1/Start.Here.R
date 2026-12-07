# Code by Joy Nakato & Laura B. Balzer
# jznakato@berkeley.edu & laura.balzer@berkeley.edu


# Simulation study: MI vs two-stage TMLE (and standardized GEE) for missing
# binary outcomes in cluster randomized trials (DGP 1).
# Computes (or loads) the true individual- and cluster-level RD/RR, then runs
# R replicates of J clusters in parallel. Each replicate's results are saved
# to res_dgp1_cv_update_slfull/. At the end, it summarises bias, SE, coverage,
# power and RMSE by method and saves everything to an .Rdata file.


rm(list=ls())

# Load required libraries
library(dplyr)
library('MASS')
library(tidyverse)
library('ltmle')
library(mice)
library(miceadds)
library(future.apply)
library(MRStdCRT) # for GEE
library(future.apply)
library(dplyr)

## load functions to generate the data
source("generate_DGP1.R")
## load functions for stage 1 estimation
source('do.stage1.R')
## load functions for doing stage 2 estimation

source('stage2.R')
source('tmle.R')
source('aps.update.R')

## load functions for standardized GEE estimators
source('std.gee.R')
source("MRStdCRT_fix.R")
## load functions for running all the estimators across R iterations
source('run.estimators.R')
## load functions for doing imputation
source('do.mi.R')


# set seed here.
set.seed(423)

N_mean <- 200
N_sd <- 10
effect<-TRUE
spec<-"simple_main_terms_imp_model_DGP1_CVupdate_SL.full"
SL.library<- c("SL.glm", "SL.earth", "SL.mean","SL.gam")
#SL.library<- c("SL.glm")
m=5
maxit=1
b0=-1
bA=1.5
#  specify the DGP

dgp <- "main" # with an effect
#dgp <- "null" # under the null

calculate_causal_estimand <- T

J_truth <- 5000
file_truth <- paste0('truth_dgp_', dgp, '_J', J_truth, '.Rdata')

if(calculate_causal_estimand){
  #  calculate truth here
  truth <- get_truth(dgp=dgp, J=J_truth, N_mean=N_mean, N_sd=N_sd, verbose=F,b0=b0,bA=bA)
  truth
  save(truth,  generate_cluster, get_delta, get_Y2, file=file_truth)
} else{
  load(file_truth)
}
truth


psi<- c(
  RD_indiv  = truth$RD.ind,   
  RR_indiv  = truth$RR.ind,   
  RD_clust  = truth$RD.clust,  
  RR_clust  = truth$RR.clust,   
  mu1_indiv = truth$int.ind,   # individual-level (size-weighted) marginal mean under A=1
  mu0_indiv = truth$con.ind,
  mu1_clust = truth$int.clust,   # cluster-level (equal-weighted) marginal mean under A=1
  mu0_clust = truth$con.clust
)



scale<-c("RD","RR")
level<-c(T,F)
verbose=F


###### test ####
# plan(sequential)
# test <- looper(dgp = dgp, J = 100, N_mean = N_mean, N_sd = N_sd, psi = psi,
#                scale = scale, verbose = FALSE, m = m, maxit = 1, level = level,
#                b0 = b0, bA = bA)


# Use multisession for Windows/Mac/Linux
plan(multisession, workers = 100)

J <- 100
R <-500


dir.create("res_dgp1_cv_update_slfull", showWarnings = FALSE)

sim_list <- future_lapply(seq_len(R), function(r) {
  out <- tryCatch(
    suppressMessages(suppressWarnings(
      looper(dgp = dgp, J = J, N_mean = N_mean, N_sd = N_sd, psi = psi,
             scale = scale, verbose =verbose, m = m, maxit = maxit, level = level,
             b0 = b0, bA = bA,SL.library = SL.library))),
    error = function(e) data.frame(method = NA_character_, error = conditionMessage(e))
  )
  out$iteration <- r
  saveRDS(out, file.path("res_dgp1_cv_update_slfull", sprintf("res_%03d.rds", r)))
  out
}, future.seed = TRUE, future.chunk.size = 1,
future.packages = c("dplyr", "mice", "miceadds", "MRStdCRT", "ltmle", "lme4", "SuperLearner"))
# Combine all simulation outputs
results <- bind_rows(sim_list)


get_performance <- function(sim_results) {
  sim_results %>%
    filter(!is.na(method), !is.na(est)) %>%
    group_by(method) %>%
    summarise(
      n_reps    = n(),
      pt_est    = mean(est),
      CI_low    = mean(CI.lo),
      CI_hi     = mean(CI.hi),
      sd_pt     = sd(est),
      ave_se    = mean(se),
      se_ratio  = mean(se) / sd(est),
      mcse_cov  = 100 * sqrt(mean(cover) * (1 - mean(cover)) / n()),
      cover     = 100 * mean(cover),
      power     = 100 * mean(reject),
      mcse_bias = sd(est) / sqrt(n()),
      bias      = mean(bias),
      rmse      = sqrt(bias^2 + sd_pt^2),
      .groups   = "drop"
    )
}


sim_results<-get_performance(sim_results=results)


# ## 4. view: cluster-level rows first
#sim_results %>% filter(grepl("_cATE$", method)) %>% print(width = Inf)
# sim_results %>% filter(grepl("_iATE$", method)) %>% print(width = Inf)
# View(sim_results)   
file.name1 <- paste('dgp_',dgp,'_R',R, '_J', J, '_N', N_mean, '_effect', effect, "spec_",spec,
                    '_date_', format(Sys.Date(), "%Y%m%d"), '.Rdata', sep='' )
save(results, sim_results, 
     truth,SL.library,file=file.name1)


# res_dir <- "res_dgp1_cv_update_slfull"        
# 
# ## 1. read and stack
# files   <- list.files(res_dir, pattern = "^res_\\d+\\.rds$", full.names = TRUE)
# length(files)                                    # should be 500
# results <- bind_rows(lapply(files, readRDS))
# sum(is.na(results$method))
# sim_results<-get_performance(sim_results=results)
