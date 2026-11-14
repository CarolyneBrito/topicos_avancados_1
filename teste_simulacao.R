## ----------------------------------------------------------------------
## SIMULACAO DE MONTE CARLO - Gompertz defeituosa e riscos competitivos
## Adaptacao MINIMA do codigo de Dionisio, baseada em application_RC(4).R
## ----------------------------------------------------------------------

rm(list = ls())
library(INLA)
library(INLAjoint)
library(MASS)

## 1. Gerar tempos latentes Gompertz defeituosos (mesmo gerador original).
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

## 2. Gerar dados longitudinais e de riscos competitivos.
gen.joint.cure.dgompertz = function(n, alpha, gammas, betas.fixed,
                                    sd.random, rho, visit.times, censor.max) {
  
  ## ALTERACAO 1: calendario de visitas da aplicacao epileptic.qol:
  ## linha de base, 3 meses, 1 ano e 2 anos (em anos).
  mestime = visit.times
  nmesindiv = length(mestime)
  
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
  
  binXs = rbinom(n, 1, 0.5) # CBZ = 0; LTG = 1
  trt = factor(ifelse(binXs == 1, "LTG", "CBZ"), levels = c("CBZ", "LTG"))
  bin = rep(binXs, each = nmesindiv)
  time = rep(mestime, n)    # ALTERACAO 2: nome 'time' como em application_RC
  nmesy = nmesindiv*n
  
  ## Biomarcador 1: ansiedade.
  linPred1 = betas.fixed[1, 1] + rep(b01, each = nmesindiv) +
    (betas.fixed[1, 2] + rep(b11, each = nmesindiv))*time +
    betas.fixed[1, 3]*bin
  anxiety = rpois(nmesy, exp(linPred1))
  
  ## Biomarcador 2: depressao.
  linPred2 = betas.fixed[2, 1] + rep(b02, each = nmesindiv) +
    (betas.fixed[2, 2] + rep(b12, each = nmesindiv))*time +
    betas.fixed[2, 3]*bin
  depress = rpois(nmesy, exp(linPred2))
  
  longDat = data.frame(id = rep(1:n, each = nmesindiv), time,
                       anxiety, depress,
                       trt = rep(trt, each = nmesindiv))
  
  ## Os dois riscos causa-especificos compartilham os quatro efeitos aleatorios.
  eta1 = gammas[1, 1] + gammas[1, 2]*b01 + gammas[1, 3]*b11 +
    gammas[1, 4]*b02 + gammas[1, 5]*b12 + gammas[1, 6]*binXs
  eta2 = gammas[2, 1] + gammas[2, 2]*b01 + gammas[2, 3]*b11 +
    gammas[2, 4]*b02 + gammas[2, 5]*b12 + gammas[2, 6]*binXs
  mu1 = exp(eta1)
  mu2 = exp(eta2)
  
  p1 = if (alpha[1] < 0) exp(mu1/alpha[1]) else rep(0, n)
  p2 = if (alpha[2] < 0) exp(mu2/alpha[2]) else rep(0, n)
  
  T1 = gen.cure.gompertz(n = n, a = alpha[1], b = mu1, p = p1)
  T2 = gen.cure.gompertz(n = n, a = alpha[2], b = mu2, p = p2)
  T = pmin(T1, T2)
  cause = ifelse(T1 <= T2, 1, 2)
  
  ## ALTERACAO 3: censura independente, com limite fixado ANTES da geracao.
  ## O limite e o maximo acompanhamento observado na aplicacao (em anos).
  u2 = runif(n = n, min = 0, max = censor.max)
  t2 = pmin(T, u2)
  status = ifelse(T < u2, cause, 0)
  event1 = as.integer(status == 1)
  event2 = as.integer(status == 2)
  
  survDat = data.frame(id = 1:n, time = t2, status, event1, event2,
                       trt, b01, b11, b02, b12)
  
  stopifnot(nrow(longDat) == n*nmesindiv,
            all(is.finite(survDat$time)),
            all(survDat$event1 + survDat$event2 == as.integer(status != 0)))
  
  return(list(survdata = survDat, longdata = longDat))
}

## 3. Valores verdadeiros: Tabela 1 da aplicacao (SEM ALTERACOES).
alpha0 = c(-1.263, -0.168)

gammas0 = rbind(
  c(-0.658, 0.686, 0.075, 0.656, -0.425, -0.656),
  c(-2.317, 1.020, 0.928, 0.789,  0.722, -0.005)
)
## Colunas: gamma0, gamma01, gamma11, gamma02, gamma12, psi.

betas.fixed0 = rbind(
  c(2.680, -0.022,  0.034),
  c(2.560, -0.027, -0.011)
)
## Colunas: intercepto, tempo, tratamento.

sd.random0 = c(0.290, 0.113, 0.262, 0.115)
rho0 = c(-0.082, 0.801, 0.031, 0.013, 0.183, -0.076)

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

## ALTERACAO 1: quatro tempos proximos dos previstos na aplicacao.
## Os tempos reais da aplicacao sao irregulares, estes sao os programados.
visit.times = c(0, 0.25, 1, 2)

## ALTERACAO 3: limite de censura obtido da propria epileptic.qol.
## Esta e uma escolha de C~Uniforme(0,limite) para a simulacao;
## NAO e uma estimativa da distribuicao de censura observada no estudo.
censor.max = max(joineRML::epileptic.qol$with.time, na.rm = TRUE) / 365.25
stopifnot(is.finite(censor.max), censor.max > max(visit.times))

nsamples = c(100, 500, 1000)
niter = 1000 # Para testar: 2 ou 5; depois voltar para 1000.
npar = length(parameters)

res.matrix = array(data = NA_real_, dim = c(niter, npar*4, length(nsamples)),
                   dimnames = list(seq_len(niter),
                                   c(paste0("mean_", names(parameters)),
                                     paste0("sd_", names(parameters)),
                                     paste0("bias_", names(parameters)),
                                     paste0("cp_", names(parameters))),
                                   nsamples))
censoring_values = array(data = NA_real_, dim = c(niter, 1, length(nsamples)),
                         dimnames = list(seq_len(niter), "censoring", nsamples))
errors = matrix("", nrow = niter, ncol = length(nsamples))

## 4. Monte Carlo.
for (j in seq_along(nsamples)) {
  for (i in seq_len(niter)) {
    set.seed(546+i)
    cat("Monte Carlo realization:", i, ", sample size:", nsamples[j], "\n")
    
    data = gen.joint.cure.dgompertz(n = nsamples[j], alpha = alpha0,
                                    gammas = gammas0, betas.fixed = betas.fixed0,
                                    sd.random = sd.random0, rho = rho0,
                                    visit.times = visit.times, censor.max = censor.max)
    survdata = data$survdata
    longdata = data$longdata
    censoring_values[i, , j] = mean(survdata$status == 0)
    
    ## ALTERACAO 4: ajuste DIRETO com dgompertzsurv, exatamente como
    ## na aplicacao. Evita os dois ajustes preliminares modS1 e modS2.
    ## ALTERACAO 5: priori fixa com precisao 0.01, igual a aplicacao.
    ## priorRandom fica no PADRAO do INLAjoint, como na aplicacao.
    ## cfg=TRUE nao e necessario para este resumo marginal (sem CCD).
    resultado = tryCatch({
      modLS_0 = joint(formSurv = list(inla.surv(time, event1) ~ trt,
                                      inla.surv(time, event2) ~ trt),
                      dataSurv = survdata,
                      basRisk = c("dgompertzsurv", "dgompertzsurv"),
                      formLong = list(anxiety ~ time + trt + (1 + time | id),
                                      depress ~ time + trt + (1 + time | id)),
                      family = c("poisson", "poisson"),
                      dataLong = longdata, id = "id", timeVar = "time",
                      assoc = list(c("SRE_ind", "SRE_ind"),
                                   c("SRE_ind", "SRE_ind")),
                      corLong = TRUE, run = FALSE,
                      control = list(int.strategy = "eb",
                                     priorSRE_ind = list(mean = 0, prec = 1),
                                     priorFixed = list(mean.intercept = 0,
                                                       prec.intercept = 0.01,
                                                       mean = 0, prec = 0.01)))
      
      ## Mantem a classe INLAjoint para summary(..., sdcor=TRUE).
      modLS = joint.run(modLS_0)
      
      ## ALTERACAO 6: resumo de desvios-padrao/correlacoes IDENTICO
      ## ao utilizado na application_RC(4).R.
      ## O INLAjoint faz a amostragem iidkd internamente.
      cols = c("mean", "sd", "0.025quant", "0.975quant")
      SDC = as.matrix(summary(modLS, sdcor = TRUE, NsampRE = 2000)$ReffList[[1]])
      if (nrow(SDC) != 10 || !all(cols %in% colnames(SDC)))
        stop("Resumo de efeitos aleatorios nao tem 10 linhas/4 colunas esperadas.")
      if (i == 1 && j == 1) {
        cat("Ordem dos efeitos aleatorios retornada pelo INLAjoint:\n")
        print(rownames(SDC))
      }
      
      ## Mesma selecao por nomes feita na tabela final da aplicacao.
      names_model = c(
        "alpha parameter for dGompertz-surv[3]", "Intercept_S1",
        "Beta for SRE_Intercept_L1_S1", "Beta for SRE_time_L1_S1",
        "Beta for SRE_Intercept_L2_S1", "Beta for SRE_time_L2_S1",
        "trtLTG_S1",
        "alpha parameter for dGompertz-surv[4]", "Intercept_S2",
        "Beta for SRE_Intercept_L1_S2", "Beta for SRE_time_L1_S2",
        "Beta for SRE_Intercept_L2_S2", "Beta for SRE_time_L2_S2",
        "trtLTG_S2",
        "Intercept_L1", "time_L1", "trtLTG_L1",
        "Intercept_L2", "time_L2", "trtLTG_L2")
      
      get_line = function(name) {
        tab = if (name %in% rownames(modLS$summary.fixed))
          modLS$summary.fixed else modLS$summary.hyperpar
        if (!name %in% rownames(tab)) stop(paste("Parameter not found:", name))
        as.numeric(tab[name, cols])
      }
      
      res = rbind(t(vapply(names_model, get_line, numeric(4))),
                  SDC[, cols, drop = FALSE])
      colnames(res) = cols
      rownames(res) = names(parameters)
      if (nrow(res) != npar || any(!is.finite(res)))
        stop("Estimativas ausentes ou nao finitas; verificar ajuste INLA.")
      res
    }, error = function(e) {
      errors[i, j] <<- conditionMessage(e)
      message("Falha na replicacao ", i, ", n=", nsamples[j], ": ", errors[i, j])
      NULL
    })
    
    if (!is.null(resultado)) {
      check_ci = as.integer(resultado[, "0.025quant"] <= parameters &
                              resultado[, "0.975quant"] >= parameters)
      bias = resultado[, "mean"] - parameters
      
      res.matrix[i, 1:npar, j] = resultado[, "mean"]
      res.matrix[i, (npar+1):(2*npar), j] = resultado[, "sd"]
      res.matrix[i, (2*npar+1):(3*npar), j] = bias
      res.matrix[i, (3*npar+1):(4*npar), j] = check_ci
    }
    
    ## Salvamento parcial: evita perder as replicacoes concluídas.
    ## NAs sao preservados e falhas nao contam artificialmente como CP=0.
    if (i %% 25 == 0 || i == niter) {
      write.csv2(res.matrix[, , j],
                 file = paste0("joint_model_CR_rep_", niter,
                               "_n_", nsamples[j], ".csv"))
      write.csv2(censoring_values[, , j],
                 file = paste0("joint_model_CR_cens_rep_", niter,
                               "_n_", nsamples[j], ".csv"))
      write.csv2(data.frame(rep = seq_len(niter), erro = errors[, j]),
                 file = paste0("joint_model_CR_errors_n_", nsamples[j], ".csv"),
                 row.names = FALSE)
    }
  }
}

## 5. Resultados de Monte Carlo.
for (j in seq_along(nsamples)) {
  validas = complete.cases(matrix(res.matrix[, 1:npar, j, drop = FALSE],
                                  ncol = npar))
  if (!any(validas)) stop(paste("Nenhum ajuste valido para n =", nsamples[j]))
  ## Mantem a dimensao de matriz mesmo se houver apenas uma replica valida.
  mat = matrix(res.matrix[validas, , j, drop = FALSE], ncol = 4*npar)
  
  resumo = data.frame(True = parameters,
                      Mean = colMeans(mat[, 1:npar, drop = FALSE]),
                      SD = colMeans(mat[, (npar+1):(2*npar), drop = FALSE]),
                      Bias = colMeans(mat[, (2*npar+1):(3*npar), drop = FALSE]),
                      CP = colMeans(mat[, (3*npar+1):(4*npar), drop = FALSE]))
  
  cat("Sample size:", nsamples[j],
      "- replicacoes validas:", sum(validas), "de", niter, "\n")
  print(round(resumo, 4))
  write.csv2(resumo,
             file = paste0("joint_model_CR_summary_n_", nsamples[j], ".csv"))
}

parameters