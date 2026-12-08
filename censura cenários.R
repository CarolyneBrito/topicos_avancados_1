cenarios <- list(
  Cenario_1 = list(
    alpha0 = c(-0.5, -0.17),
    gammas0 = rbind(c(-0.66, 0.66, -0.43, -0.66),
                    c(-2.32, 0.79,  0.72, -0.02)),
    betas.fixed0 = c(2.56, -0.03, -0.01, -0.01),
    sd.random0 = c(0.40, 0.40),
    rho0 = -0.08       
  ),
  
  Cenario_2 = list(
    alpha0 = c(-1.30, -0.65),
    gammas0 = rbind(c( 0.65,  1.20, 0.80, -0.50),
                    c(-0.20, -0.60, 0.80,  0.60)),
    betas.fixed0 = c(2.20, -0.75, 0.30, 0.50),
    sd.random0 = c(0.60, 0.80),
    rho0 = 0.20
  ),
  Cenario_3 = list(
    alpha0 = c(-2.00, -1.10),
    gammas0 = rbind(c(0.20,  0.50, 0.70, -0.50),
                    c(-1.20, -0.70, 0.50,  0.30)),
    betas.fixed0 = c(2.00, -0.40, 0.20, 0.30),
    sd.random0 = c(0.50, 0.60),
    rho0 = -0.5
  )
)

# Configuracoes
ns = c(100, 500, 1000)
B = 1000

resultados_censura = list()
set.seed(546)

for (nome in names(cenarios)) {
  pars = cenarios_alta[[nome]]
  for (n in ns) {
    cens = numeric(B)
    causa1 = numeric(B)
    causa2 = numeric(B)
    for (i in 1:B) {
      dados = gen.joint.cure.dgompertz(n = n, alpha = pars$alpha, gammas = pars$gammas,
                                       betas.fixed = betas.fixed0, sd.random = sd.random0,
                                       rho = rho0, gap = 0.3, followup = 0.9)
      status = as.numeric(as.character(dados$survdata$status))
      cens[i] = mean(status == 0) * 100
      causa1[i] = mean(status == 1) * 100
      causa2[i] = mean(status == 2) * 100
    }
    
    resultados = cbind(cens, causa1, causa2)
    resumo = round(rbind(Min = apply(resultados, 2, min), Mean = colMeans(resultados),
                         Median = apply(resultados, 2, median), Max = apply(resultados, 2, max),
                         SD = apply(resultados, 2, sd)), 2)
    resultados_censura[[paste(nome, n, sep = "_n_")]] = resumo
  }
}
resultados_censura