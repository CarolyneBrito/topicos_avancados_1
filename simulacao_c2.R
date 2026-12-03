## -----
## Code of Simulation studies
## Monte Carlo replicates
## Defective Gompertz joint model with competing risks
## Extension of the simulation code by Dionisio Neto et al.
## One longitudinal biomarker, two random effects and two competing causes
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
                                    sd.random, rho, gap, followup, prob.trt = 0.8) {
  
  #nmesindiv = followup/gap + 1
  mestime = seq(0, followup, by = gap)
  nmesindiv = length(mestime)
  
  R = matrix(c(1, rho,
               rho, 1), nrow = 2, byrow = TRUE)
  Sigma = diag(sd.random) %*% R %*% diag(sd.random)
  
  MVnorm = mvrnorm(n = n, mu = rep(0, 2), Sigma = Sigma)
  b_int = MVnorm[, 1]
  b_slo = MVnorm[, 2]
  
  binXs = rbinom(n, 1, prob.trt) # CBZ = 0; LTG = 1
  trt = factor(ifelse(binXs == 1, "LTG", "CBZ"), levels = c("CBZ", "LTG"))
  bin = rep(binXs, each = nmesindiv)
  ctsX = round(runif(n, 0, 1), 5) # x2: continuous covariate
  cts = rep(ctsX, each = nmesindiv)
  #mestime = seq(0, followup, gap)
  timej = rep(mestime, n)
  nmesy = nmesindiv*n
  
  ## One longitudinal outcome: values inspired by depression in the application.
  ## Indexing follows Eq. (10): beta2 multiplies x1 (binary), beta3 x2 (uniform).
  linPred = betas.fixed[1] + rep(b_int, each = nmesindiv) +
    (betas.fixed[2] + rep(b_slo, each = nmesindiv))*timej +
    betas.fixed[3]*bin + betas.fixed[4]*cts
  biomarker = rpois(nmesy, exp(linPred))
  
  longDat = data.frame(id = rep(1:n, each = nmesindiv), timej,
                       biomarker, cts,
                       trt = rep(trt, each = nmesindiv))
  
  ## Cause-specific hazards: h_ir(t) = exp(alpha_r*t + eta_ir)
  eta1 = gammas[1, 1] + gammas[1, 2]*b_int + gammas[1, 3]*b_slo +
    gammas[1, 4]*binXs
  eta2 = gammas[2, 1] + gammas[2, 2]*b_int + gammas[2, 3]*b_slo +
    gammas[2, 4]*binXs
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
                       trt, b_int, b_slo)
  
  return(list(survdata = survDat, longdata = longDat))
}


## 3. [True values: five scenarios]
## Altere os valores em cada um dos cinco blocos abaixo.
## Todos os blocos começam com os valores originais, apenas como referência.
## gammas0: colunas = gamma0, gamma1 (b_int), gamma2 (b_slo), psi (tratamento)
## betas.fixed0: beta0, beta1, beta2, beta3
## sd.random0: DP do intercepto e da inclinação aleatórios

nsamples = c(100, 500, 1000) # c(100, 500, 1000)
niter = 1000
resultados = list()

for (k in 1:10) {
  
  ## ==================== CENARIO 1 ====================
  if (k == 1) {
    alpha0 = c(-1.50, -1.00)
    
    gammas0 = rbind(c(-0.40,  0.60, 0.40, -0.30),
                    c(-1.30, -0.50, 0.70,  0.30))
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30)
    
    sd.random0 = c(0.50, 0.50)
    
    rho0 = 0.20
    prob.trt0 = 0.8
    gap0 = 0.3
    followup0 = 0.9
  }
  
  ## ==================== CENARIO 2 ====================
  if (k == 2) {
    alpha0 = c(-1.80, -1.30)
    
    gammas0 = rbind(c(-0.50,  0.70, -0.40, -0.40),
                    c(-1.20, -0.60,  0.50,  0.40))
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30)
    
    sd.random0 = c(0.50, 0.50)
    
    rho0 = 0.20
    prob.trt0 = 0.8
    gap0 = 0.3
    followup0 = 0.9
  }
  
  ## ==================== CENARIO 3 ====================
  if (k == 3) {
    alpha0 = c(-1.30, -1.80)
    
    gammas0 = rbind(c(-1.10,  0.80, -0.50,  0.40),
                    c(-0.60, -0.60,  0.80, -0.30))
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30)
    
    sd.random0 = c(0.50, 0.50)
    
    rho0 = 0.20
    prob.trt0 = 0.8
    gap0 = 0.3
    followup0 = 0.9
  }
  
  ## ==================== CENARIO 4 ====================
  if (k == 4) {
    alpha0 = c(-1.40, -1.80)
    
    gammas0 = rbind(c(-0.90,  0.70, -0.60,  0.50),
                    c(-0.70, -0.50,  0.70, -0.40))
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30)
    
    sd.random0 = c(0.50, 0.50)
    
    rho0 = 0.20
    prob.trt0 = 0.8
    gap0 = 0.3
    followup0 = 0.9
  }
  
  ## ==================== CENARIO 5 ====================
  if (k == 5) {
    alpha0 = c(-0.80, -1.20)
    gammas0 = rbind(c(-0.10, -1.00,  1.20,  0.60),
                    c( 0.30,  1.00, -1.00, -0.40))
    
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30)
    
    sd.random0 = c(0.50, 0.50)
    
    rho0 = 0.20
    prob.trt0 = 0.8
    gap0 = 0.3
    followup0 = 0.9
  }
  ## ==================== CENARIO 6 ====================
  if (k == 6) {
    alpha0 = c(-1.50, -1.00)
    
    gammas0 = rbind(c(-0.40,  0.60, 0.40, -0.30),
                    c(-1.30, -0.50, 0.70,  0.30))
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30)
    
    sd.random0 = c(0.50, 0.50)
    
    rho0 = 0.80
    prob.trt0 = 0.8
    gap0 = 0.3
    followup0 = 0.9
  }
  
  ## ==================== CENARIO 7 ====================
  if (k == 7) {
    alpha0 = c(-1.80, -1.30)
    
    gammas0 = rbind(c(-0.50,  0.70, -0.40, -0.40),
                    c(-1.20, -0.60,  0.50,  0.40))
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30)
    
    sd.random0 = c(0.50, 0.50)
    
    rho0 = 0.80
    prob.trt0 = 0.8
    gap0 = 0.3
    followup0 = 0.9
  }
  
  ## ==================== CENARIO 8 ====================
  if (k == 8) {
    alpha0 = c(-1.30, -1.80)
    
    gammas0 = rbind(c(-1.10,  0.80, -0.50,  0.40),
                    c(-0.60, -0.60,  0.80, -0.30))
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30)
    
    sd.random0 = c(0.50, 0.50)
    
    rho0 = 0.80
    prob.trt0 = 0.8
    gap0 = 0.3
    followup0 = 0.9
  }
  
  ## ==================== CENARIO 9 ====================
  if (k == 9) {
    alpha0 = c(-1.40, -1.80)
    
    gammas0 = rbind(c(-0.90,  0.70, -0.60,  0.50),
                    c(-0.70, -0.50,  0.70, -0.40))
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30)
    
    sd.random0 = c(0.50, 0.50)
    
    rho0 = 0.80
    prob.trt0 = 0.8
    gap0 = 0.3
    followup0 = 0.9
  }
  
  ## ==================== CENARIO 10 ====================
  if (k == 10) {
    alpha0 = c(-0.80, -1.20)
    gammas0 = rbind(c(-0.10, -1.00,  1.20,  0.60),
                    c( 0.30,  1.00, -1.00, -0.40))
    
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30)
    
    sd.random0 = c(0.50, 0.50)
    
    rho0 = 0.80
    prob.trt0 = 0.8
    gap0 = 0.3
    followup0 = 0.9
  }
  
  parameters = c(alpha0[1], gammas0[1, ], alpha0[2], gammas0[2, ],
                 betas.fixed0, sd.random0, rho0)
  names(parameters) = c("alpha1", "gamma0_1", "gamma1_1", "gamma2_1", "psi1",
                        "alpha2", "gamma0_2", "gamma1_2", "gamma2_2", "psi2",
                        "beta0", "beta1", "beta2", "beta3",
                        "sd.int", "sd.slo", "rho")
  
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
      print(paste("Cenario:", k, ", Monte Carlo realization:", i,
                  ", sample size:", nsamples[j]))
      
      ## Generate data
      data = gen.joint.cure.dgompertz(n = nsamples[j], alpha = alpha0,
                                      gammas = gammas0, betas.fixed = betas.fixed0,
                                      sd.random = sd.random0, rho = rho0,
                                      gap = gap0, followup = followup0,
                                      prob.trt = prob.trt0)
      survdata = data$survdata
      longdata = data$longdata
      
      ## Fit cause-specific survival models (same preliminary step as Dionisio)
      modS1 = inla(inla.surv(time, event1) ~ trt + b_int + b_slo,
                   data = survdata, family = "dgompertzsurv",
                   control.inla = list(cmin = 0),
                   control.fixed = list(prec.intercept = 1),
                   control.family = list(hyper = list(alpha = list(param = c(0, 0.001)))))
      
      modS2 = inla(inla.surv(time, event2) ~ trt + b_int + b_slo,
                   data = survdata, family = "dgompertzsurv",
                   control.inla = list(cmin = 0),
                   control.fixed = list(prec.intercept = 1),
                   control.family = list(hyper = list(alpha = list(param = c(0, 0.001)))))
      
      ## Fit the joint model with one biomarker and two competing causes
      modLS_0 = joint(formSurv = list(inla.surv(time, event1) ~ trt,
                                      inla.surv(time, event2) ~ trt),
                      dataSurv = survdata,
                      basRisk = c("dgompertzsurv", "dgompertzsurv"), NbasRisk = 50,
                      formLong = biomarker ~ timej + trt + cts + (1 + timej | id),
                      family = "poisson",
                      dataLong = longdata, id = "id", timeVar = "timej",
                      assoc = c("SRE_ind", "SRE_ind"),
                      corLong = FALSE, run = FALSE,
                      control = list(int.strategy = "eb",
                                     priorSRE_ind = list(mean = 0, prec = 1),
                                     priorFixed = list(mean.intercept = 0,
                                                       prec.intercept = 0.1,
                                                       mean = 0, prec = 0.1)))
      modLS_0$.args$control.family[[2]] = modS1$.args$control.family
      modLS_0$.args$control.family[[3]] = modS2$.args$control.family
      modLS_0$.args$control.inla$cmin = 0
      modLS = joint.run(modLS_0, class = "inla")
      
      ## Sample the two SDs and the correlation of the shared random effects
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
        "alpha parameter for dGompertz-surv[2]", "Intercept_S1",
        "Beta for SRE_Intercept_L1_S1", "Beta for SRE_timej_L1_S1",
        "trtLTG_S1",
        "alpha parameter for dGompertz-surv[3]", "Intercept_S2",
        "Beta for SRE_Intercept_L1_S2", "Beta for SRE_timej_L1_S2",
        "trtLTG_S2",
        "Intercept_L1", "timej_L1", "trtLTG_L1", "cts_L1")
      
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
        write.csv2(res.matrix[, , j], file = paste0("joint_model_CR_cenario_", k, "_rep_", niter,
                                                    "_n_", nsamples[j], ".csv"))
        write.csv2(censoring_values[, , j], file = paste0("joint_model_CR_cenario_", k, "_cens_rep_", niter,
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
    nome = paste0("Cenario_", k, "_n_", nsamples[j])
    resultados[[nome]] = resumo
    write.csv2(resumo, file = paste0("joint_model_CR_summary_", nome, ".csv"))
  }
  
} # Fim do loop dos cinco cenários


## 6. [Results of all scenarios]
for (nome in names(resultados)) {
  cat("\n", nome, "\n")
  print(round(resultados[[nome]], 4))
}

# Uma tabela única com os resultados de todos os cenários
resultados_finais = dplyr::bind_rows(
  lapply(resultados, function(x) tibble::rownames_to_column(x, "Parametro")),
  .id = "Cenario_n"
)

write.csv2(resultados_finais, "joint_model_CR_todos_cenarios.csv", row.names = FALSE)
