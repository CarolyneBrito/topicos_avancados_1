## -----
## Code of Simulation studies
## Monte Carlo replicates
## Defective Gompertz joint model with competing risks
## Extension of the simulation code by Dionisio Neto et al.
## -----

## [Libraries]
## Please install the INLA package in your machine (https://www.r-inla.org/download-install)
# install.packages("pacman")
# install.packages("cmprsk")
# #
# install.packages("BiocManager")
# if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
# BiocManager::install(c("graph", "Rgraphviz"), dep=TRUE)
#
# install.packages("INLAjoint")
# install.packages("INLA", repos=c(getOption("repos"), INLA="https://inla.r-inla-download.org/R/stable"), dep=TRUE)

pacman::p_load(survival, joineRML, INLA, INLAjoint, 
               tidyverse, survminer, cmprsk, gridExtra)

rm(list = ls())
library(INLA)
library(INLAjoint)
library(MASS)


## 1. [Generate latent times from the defective Gompertz distribution]
## The two latent times are generated separately; censoring is applied only
## after the first competing event has been determined.
gen.cure.gompertz = function(n, a, b, p) {
  if (length(b) == 1) b = rep(b, n)
  if (length(p) == 1) p = rep(p, n)
  rm = rbinom(n = n, size = 1, prob = 1-p)
  t = rep(Inf, n)
  for (i in 1:n) {
    if (rm[i] == 1) {
      u = runif(n = 1, min = 0, max = 1-p[i])
      t[i] = if (a == 0) -log1p(-u)/b[i] else
        log1p(-(a/b[i])*log1p(-u))/a
    }
  }
  return(t)
}


## 2. [Generate longitudinal and competing-risks survival data]
gen.joint.cure.dgompertz = function(n, alpha, gammas, betas.fixed,
                                    sd.random, rho, gap, followup) {
  
  nmesindiv = followup/gap + 1
  
  R = matrix(c(1,      rho[1], rho[2], rho[3],
               rho[1], 1,      rho[4], rho[5],
               rho[2], rho[4], 1,      rho[6],
               rho[3], rho[5], rho[6], 1), nrow = 4, byrow = TRUE)
  Sigma = diag(sd.random) %*% R %*% diag(sd.random)
  
  MVnorm = mvrnorm(n = n, mu = rep(0, 4), Sigma = Sigma)
  b01 = MVnorm[, 1]
  b11 = MVnorm[, 2]
  b02 = MVnorm[, 3]
  b12 = MVnorm[, 4]
  
  binXs = rbinom(n, 1, 0.8) # CBZ = 0; LTG = 1
  trt = factor(ifelse(binXs == 1, "LTG", "CBZ"), levels = c("CBZ", "LTG"))
  bin = rep(binXs, each = nmesindiv)
  mestime = seq(0, followup, gap)
  timej = rep(mestime, n)
  nmesy = nmesindiv*n
  
  ## Longitudinal outcome 1: anxiety
  linPred1 = betas.fixed[1, 1] + rep(b01, each = nmesindiv) +
    (betas.fixed[1, 2] + rep(b11, each = nmesindiv))*timej +
    betas.fixed[1, 3]*bin
  anxiety = rpois(nmesy, exp(linPred1))
  
  ## Longitudinal outcome 2: depression
  linPred2 = betas.fixed[2, 1] + rep(b02, each = nmesindiv) +
    (betas.fixed[2, 2] + rep(b12, each = nmesindiv))*timej +
    betas.fixed[2, 3]*bin
  depress = rpois(nmesy, exp(linPred2))
  
  longDat = data.frame(id = rep(1:n, each = nmesindiv), timej,
                       anxiety, depress,
                       trt = rep(trt, each = nmesindiv))
  
  ## Cause-specific hazards: h_ir(t) = exp(alpha_r*t + eta_ir)
  eta1 = gammas[1, 1] + gammas[1, 2]*b01 + gammas[1, 3]*b11 +
    gammas[1, 4]*b02 + gammas[1, 5]*b12 + gammas[1, 6]*binXs
  eta2 = gammas[2, 1] + gammas[2, 2]*b01 + gammas[2, 3]*b11 +
    gammas[2, 4]*b02 + gammas[2, 5]*b12 + gammas[2, 6]*binXs
  mu1 = exp(eta1)
  mu2 = exp(eta2)
  
  ## Cause-specific cure and overall cure probabilities
  p1 = if (alpha[1] < 0) exp(mu1/alpha[1]) else rep(0, n)
  p2 = if (alpha[2] < 0) exp(mu2/alpha[2]) else rep(0, n)
  
  ## Competing latent failure times, conditionally independent given b_i
  T1 = gen.cure.gompertz(n = n, a = alpha[1], b = mu1, p = p1)
  T2 = gen.cure.gompertz(n = n, a = alpha[2], b = mu2, p = p2)
  T = pmin(T1, T2)
  cause = ifelse(T1 <= T2, 1, 2)
  
  ## One censoring time for both competing risks
  t_finite = ifelse(is.finite(T), T, 0)
  u2 = runif(n = n, min = 0, max = max(t_finite))
  t2 = pmin(T, u2)
  status = ifelse(T < u2, cause, 0)
  event1 = as.integer(status == 1)
  event2 = as.integer(status == 2)
  
  survDat = data.frame(id = 1:n, time = t2, status, event1, event2,
                       trt, b01, b11, b02, b12)
  
  return(list(survdata = survDat, longdata = longDat))
}


## 3. [True parameter values: Table 1 of the competing-risks application]
alpha0 = c(-1.26, -0.17)

gammas0 = rbind(c(-0.66, 0.69, 0.07, 0.67, -0.42, -0.67),
                c(-2.32, 1.02, 0.93, 0.79,  0.72, -0.01))
## Columns: gamma0, gamma01, gamma11, gamma02, gamma12, psi

betas.fixed0 = rbind(c(2.68, -0.02,  0.03),
                     c(2.56, -0.03, -0.01)
)
## Columns: intercept, time, treatment

sd.random0 = c(0.6,0.5,0.6,0.5)
#sd.random0 = c(0.5,0.5,0.4,0.4)
#sd.random0 = c(0.290, 0.113, 0.262, 0.115)
#rho0 = c(0,0,0,0,0,0)
rho0 = c(-0.08, 0.80, 0.03, 0.02, 0.18, -0.08)
## Correlations: (b01,b11), (b01,b02), (b01,b12),
##               (b11,b02), (b11,b12), (b02,b12)

parameters = c(alpha0[1], gammas0[1, ], alpha0[2], gammas0[2, ],
               betas.fixed0[1, ], betas.fixed0[2, ], sd.random0, rho0)
names(parameters) = c("alpha1", "gamma0_1", "gamma01_1", "gamma11_1",
                      "gamma02_1", "gamma12_1", "psi1",
                      "alpha2", "gamma0_2", "gamma01_2", "gamma11_2",
                      "gamma02_2", "gamma12_2", "psi2",
                      "beta01", "beta11", "beta21",
                      "beta02", "beta12", "beta22",
                      "sd_b01", "sd_b11", "sd_b02", "sd_b12",
                      "rho_b01_b11", "rho_b01_b02", "rho_b01_b12",
                      "rho_b11_b02", "rho_b11_b12", "rho_b02_b12")

nsamples = c(1000)#, 500, 1000)
niter = 10
npar = length(parameters)

res.matrix = array(data = NA, dim = c(niter, npar*4, length(nsamples)),
                   dimnames = list(1:niter,
                                   c(paste0("mean_", names(parameters)),
                                     paste0("sd_", names(parameters)),
                                     paste0("bias_", names(parameters)),
                                     paste0("cp_", names(parameters))),
                                   nsamples))

censoring_values = array(data = NA, dim = c(niter, 1, length(nsamples)),
                         dimnames = list(1:niter, "censoring", nsamples))


## 4. [Monte Carlo replications]
for (j in 1:length(nsamples)) {
  for (i in 1:niter) {
    set.seed(546+i)
    print(paste("Monte Carlo realization:", i, ", sample size:", nsamples[j]))
    
    ## Generate data
    data = gen.joint.cure.dgompertz(n = nsamples[j], alpha = alpha0,
                                    gammas = gammas0, betas.fixed = betas.fixed0,
                                    sd.random = sd.random0, rho = rho0,
                                    gap = 0.3, followup = 0.9)
    survdata = data$survdata
    longdata = data$longdata
    
    ## Fit cause-specific survival models (same preliminary step as Dionisio)
    modS1 = inla(inla.surv(time, event1) ~ trt + b01 + b11 + b02 + b12,
                 data = survdata, family = "dgompertzsurv",
                 control.inla = list(cmin = 0),
                 control.fixed = list(prec.intercept = 1),
                 control.family = list(hyper = list(alpha = list(param = c(0, 0.001)))))
    
    modS2 = inla(inla.surv(time, event2) ~ trt + b01 + b11 + b02 + b12,
                 data = survdata, family = "dgompertzsurv",
                 control.inla = list(cmin = 0),
                 control.fixed = list(prec.intercept = 1),
                 control.family = list(hyper = list(alpha = list(param = c(0, 0.001)))))
    
    ## Fit the joint model with two biomarkers and two competing causes
    modLS_0 = joint(formSurv = list(inla.surv(time, event1) ~ trt,
                                    inla.surv(time, event2) ~ trt),
                    dataSurv = survdata,
                    basRisk = c("dgompertzsurv", "dgompertzsurv"), NbasRisk = 50,
                    formLong = list(anxiety ~ timej + trt + (1 + timej | id),
                                    depress ~ timej + trt + (1 + timej | id)),
                    family = c("poisson", "poisson"),
                    dataLong = longdata, id = "id", timeVar = "timej",
                    assoc = list(c("SRE_ind", "SRE_ind"),
                                 c("SRE_ind", "SRE_ind")),
                    corLong = TRUE, run = FALSE,
                    control = list(int.strategy = "eb",
                                   priorSRE_ind = list(mean = 0, prec = 1),
                                   priorFixed = list(mean.intercept = 0,
                                                     prec.intercept = 0.1,
                                                     mean = 0, prec = 0.1)))
    modLS_0$.args$control.family[[3]] = modS1$.args$control.family
    modLS_0$.args$control.family[[4]] = modS2$.args$control.family
    modLS_0$.args$control.inla$cmin = 0
    modLS = joint.run(modLS_0, class = "inla")
    
    ## Sample SDs and correlations of the four shared random effects
    MC_samples = inla.iidkd.sample(10^4, modLS, "IDIntercept_L1", return.cov = TRUE)
    ref_vals = t(sapply(MC_samples, function(Sigma) {
      sds = sqrt(diag(Sigma))
      cors = cov2cor(Sigma)
      c(sds, cors[lower.tri(cors)])
    }))
    resRE = t(apply(ref_vals, 2, function(x) {
      c(mean(x), sd(x), quantile(x, probs = c(0.025, 0.975)))
    }))
    
    ## Extract regression, association and shape parameters by their names
    names_model = c(
      "alpha parameter for dGompertz-surv[3]", "Intercept_S1",
      "Beta for SRE_Intercept_L1_S1", "Beta for SRE_timej_L1_S1",
      "Beta for SRE_Intercept_L2_S1", "Beta for SRE_timej_L2_S1",
      "trtLTG_S1",
      "alpha parameter for dGompertz-surv[4]", "Intercept_S2",
      "Beta for SRE_Intercept_L1_S2", "Beta for SRE_timej_L1_S2",
      "Beta for SRE_Intercept_L2_S2", "Beta for SRE_timej_L2_S2",
      "trtLTG_S2",
      "Intercept_L1", "timej_L1", "trtLTG_L1",
      "Intercept_L2", "timej_L2", "trtLTG_L2")
    
    get_line = function(name) {
      tab = if (name %in% rownames(modLS$summary.fixed))
        modLS$summary.fixed else modLS$summary.hyperpar
      if (!name %in% rownames(tab)) stop(paste("Parameter not found:", name))
      as.numeric(tab[name, c("mean", "sd", "0.025quant", "0.975quant")])
    }
    
    res = rbind(t(sapply(names_model, get_line)), resRE)
    colnames(res) = c("mean", "sd", "0.025quant", "0.975quant")
    rownames(res) = names(parameters)
    res = as.data.frame(res)
    
    check_ci = 1 * ((res$`0.025quant` <= parameters) &
                      (res$`0.975quant` >= parameters))
    bias = res$mean - parameters
    
    ## Saving results
    res.matrix[i, 1:npar, j] = res$mean
    res.matrix[i, (npar+1):(2*npar), j] = res$sd
    res.matrix[i, (2*npar+1):(3*npar), j] = bias
    res.matrix[i, (3*npar+1):(4*npar), j] = check_ci
    censoring_values[i, , j] = mean(survdata$status == 0)
    
    if (i == niter) {
      write.csv2(res.matrix[, , j], file = paste0("joint_model_CR_rep_", niter,
                                                  "_n_", nsamples[j], ".csv"))
      write.csv2(censoring_values[, , j], file = paste0("joint_model_CR_cens_rep_", niter,
                                                        "_n_", nsamples[j], ".csv"))
    }
  }
}


## 5. [Monte Carlo results]
for (j in 1:length(nsamples)) {
  resumo = data.frame(True = parameters,
                      Mean = colMeans(res.matrix[, 1:npar, j]),
                      SD = colMeans(res.matrix[, (npar+1):(2*npar), j]),
                      Bias = colMeans(res.matrix[, (2*npar+1):(3*npar), j]),
                      CP = colMeans(res.matrix[, (3*npar+1):(4*npar), j]))
  print(paste("Sample size:", nsamples[j]))
  print(round(resumo, 4))
  write.csv2(resumo, file = paste0("joint_model_CR_summary_n_", nsamples[j], ".csv"))
}

parameters

