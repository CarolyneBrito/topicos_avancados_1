
calibra_gompertz_defectivo <- function(p0, T_max, q = 0.90) {
  alpha  <- (1 / T_max) * log(1 - log(1 - q * (1 - p0)) / log(p0))
  gamma0 <- log(alpha * log(p0))
  
  S0 <- function(t) exp(-(exp(gamma0) / alpha) * (exp(alpha * t) - 1))
  prop_eventos <- function(t) (1 - S0(t)) / (1 - p0)
  
  list(
    alpha = round(alpha, 3),
    gamma0 = round(gamma0, 3),
    p0_check = round(S0(Inf), 3),
    meia_vida_risco = round(log(2) / abs(alpha), 2),
    eventos_ate_25pct_T = round(prop_eventos(0.25 * T_max), 3),
    eventos_ate_50pct_T = round(prop_eventos(0.50 * T_max), 3),
    eventos_ate_Tmax    = round(prop_eventos(T_max), 3)
  )
}

# Exemplo para T_max = 5 e 40% de cura basal:
calibra_gompertz_defectivo(p0 = 0.40, T_max = 5, q = 0.90)


# Exemplos
calibra_gompertz_defectivo(p0 = 0.664, T_max = 1.68, q = 0.90) ## cenario anterior
calibra_gompertz_defectivo(p0 = 0.664, T_max = 5, q = 0.90)


estudar_gompertz_defectivo <- function(alpha, gamma0, tempos = c(0, 1, 2, 3, 5)) {
  if (alpha >= 0) {
    stop("Para o regime defectivo (fração de cura > 0), utilize alpha < 0.")
  }
  
  # Funções basais
  h0 <- function(t) exp(alpha * t + gamma0)
  H0 <- function(t) (exp(gamma0) / alpha) * (exp(alpha * t) - 1)
  S0 <- function(t) exp(-H0(t))
  
  # Quantidades resumo
  h0_inicial <- h0(0)
  p0         <- exp(exp(gamma0) / alpha)          # Fração de cura basal S0(Inf)
  meia_vida  <- log(2) / abs(alpha)               # Tempo para h0(t) cair pela metade
  
  # Quantil t_q do tempo de falha entre os indivíduos suscetíveis (não curados)
  quantil_susc <- function(q) {
    (1 / alpha) * log(1 - log(1 - q * (1 - p0)) / log(p0))
  }
  
  resumo <- data.frame(
    Metrica = c(
      "Risco inicial h0(0)",
      "Fração de cura basal (p0)",
      "Proporção de suscetíveis (1 - p0)",
      "Meia-vida do risco (t_1/2)",
      "Mediana de falha dos suscetíveis (t_50%)",
      "Tempo até 90% dos eventos (t_90%)"
    ),
    Valor = round(c(
      h0_inicial,
      p0,
      1 - p0,
      meia_vida,
      quantil_susc(0.50),
      quantil_susc(0.90)
    ), 4)
  )

  
  tabela_temporal <- data.frame(
    t                  = tempos,
    h0_t               = round(h0(tempos), 4),
    S0_t               = round(S0(tempos), 4),
    Prop_Eventos_Acum  = round((1 - S0(tempos)) / (1 - p0), 4),
    Prop_Eventos_Pct   = paste0(round(100 * (1 - S0(tempos)) / (1 - p0), 1), "%")
  )
  
  list(
    parametros = c(alpha = alpha, gamma0 = gamma0),
    resumo = resumo,
    trajetoria = tabela_temporal
  )
}

# (alpha = -1.26, gamma0 = -0.66):
diag_atual <- estudar_gompertz_defectivo(alpha = -1.26, gamma0 = -0.66, tempos = c(0, 0.5, 1, 2, 3, 5))
print(diag_atual$resumo, row.names = FALSE)
print(diag_atual$trajetoria, row.names = FALSE)
