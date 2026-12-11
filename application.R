## -----
## CODE OF APPLICATION - COMPETING RISKS
##
## Extension of:
## A NEW APPROACH FOR JOINT CURE MODELLING USING THE
## DEFECTIVE GOMPERTZ DISTRIBUTION
##
## Data: epileptic.qol
##
## Competing risks:
## Cause 1 = unacceptable adverse effects
## Cause 2 = inadequate seizure control
##
## Longitudinal outcomes:
## anxiety + depress
## -----


## [Libraries]
## Please install the INLA package in your machine (https://www.r-inla.org/download-install)
# install.packages("pacman")
# install.packages("cmprsk")
#
# install.packages("BiocManager")
# if (!requireNamespace("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# BiocManager::install(c("graph", "Rgraphviz"), dep=TRUE)
#
# install.packages("INLAjoint")
# install.packages("INLA", repos=c(getOption("repos"), INLA="https://inla.r-inla-download.org/R/stable"), dep=TRUE)

pacman::p_load(survival, joineRML, INLA, INLAjoint, 
               tidyverse, survminer, cmprsk, gridExtra)


## 1. [Load data]
set.seed(1)
data <- joineRML::epileptic.qol
data$time      <- data$time / 365.25
data$with.time <- data$with.time / 365.25

## Longitudinal dataset
epileptic.l <- data[, -c(2, 4, 9)]
## Survival dataset
epileptic.s <- data[!duplicated(data$id), c("id", "with.time", "trt", "with.status")]

## Reference treatment = CBZ
epileptic.l$trt <- relevel(factor(epileptic.l$trt), ref = "CBZ")
epileptic.s$trt <- relevel(factor(epileptic.s$trt), ref = "CBZ")

## Construct cause-specific event indicators
# with.status:
# 0 = censored
# 1 = unacceptable adverse effects
# 2 = inadequate seizure control

epileptic.s$event1 <- as.integer(epileptic.s$with.status == 1)
epileptic.s$event2 <- as.integer(epileptic.s$with.status == 2)

# Indicator of occurrence of any event
epileptic.s$event_any <- as.integer(epileptic.s$with.status != 0)

## Check consistency
stopifnot(all(epileptic.s$event1 + epileptic.s$event2 == epileptic.s$event_any))

## 2. [Descriptive analysis]
head(epileptic.l)
head(epileptic.s)

dim(epileptic.l)
dim(epileptic.s)

## Longitudinal measures per patient
table(table(epileptic.l$id))
prop.table(table(table(epileptic.l$id)))

## Cause/event proportions
table(epileptic.s$with.status)
prop.table(table(epileptic.s$with.status))

# Number and proportion by treatment
table(epileptic.s$trt, epileptic.s$with.status)
prop.table(table(epileptic.s$trt, epileptic.s$with.status), margin = 1)


## Kaplan-Meier curve: Overall event-free survival
kmfit <- survfit(Surv(with.time, event_any) ~ trt, data = epileptic.s)
plot(kmfit, xlab = "Time (Years)", ylab = "Event-free survival probability",
     main = "", ylim = c(0, 1), conf.int = FALSE)
grid()
dev.off()


## Nonparametric cumulative incidence functions
cif_all <- cmprsk::cuminc(ftime   = epileptic.s$with.time,
                         fstatus = epileptic.s$with.status,
                         cencode = 0)
print(cif_all)
plot(cif_all, xlab = "Time (Years)", ylab = "Cumulative incidence")

cif_trat <- cmprsk::cuminc(ftime   = epileptic.s$with.time,
                          fstatus = epileptic.s$with.status,
                          group   = epileptic.s$trt,
                          cencode = 0)
print(cif_trat)
plot(cif_trat, xlab = "Time (Years)", ylab = "Cumulative incidence")



# Initial plot
t_max <- max(epileptic.s$with.time, na.rm = TRUE)
get_cif <- function(obj, t) {
  i <- findInterval(t, obj$time)
  ifelse(i == 0, 0, obj$est[pmax(i, 1)])
}

theme_plot <- theme_bw(base_size = 10) +
  theme(panel.grid.major = element_line(color = "grey93", linewidth = 0.2),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", linewidth = 0.4),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 8, color = "black"),
        axis.ticks = element_line(color = "black"),
        axis.ticks.length = grid::unit(0.2, "cm"),
        legend.position = c(0.5, 1.02),
        legend.justification = c(0.5, 0),
        legend.direction = "horizontal", legend.title = element_blank(),
        legend.text = element_text(size = 8),
        strip.background = element_blank(), strip.text = element_text(size = 9),
        plot.title = element_text(size = 10, hjust = 0.5),
        plot.margin = margin(8, 5, 5, 5))

# Plot 1: Overall CIFs and total incidence 
tt <- sort(unique(c(0, t_max, cif_all[["1 1"]]$time,
                    cif_all[["1 2"]]$time)))
F1 <- get_cif(cif_all[["1 1"]], tt)
F2 <- get_cif(cif_all[["1 2"]], tt)

df1 <- data.frame(time = rep(tt, 3),
                  cif = c(F1, F2, F1 + F2),
                  curva = factor(rep(c("Cause 1", "Cause 2", "Any event"),
                                     each = length(tt)),
                                 levels = c("Cause 1", "Cause 2", "Any event")))
df1$panel <- " "

p1 <- ggplot(df1, aes(time, cif, linetype = curva, color = curva)) +
  geom_step(linewidth = 0.4) +
  facet_wrap(~ panel, nrow = 1) +
  scale_color_manual(values = c("Cause 1" = "black",
                                "Cause 2" = "black",
                                "Any event" = "grey50"), guide = "none") +
  scale_linetype_manual(values = c("Cause 1" = "solid",
                                   "Cause 2" = "longdash",
                                   "Any event" = "dotdash")) +
  scale_x_continuous(breaks = seq(0, ceiling(t_max), 2),
                     limits = c(0, t_max),
                     expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(0, 1, 0.1)) +
  coord_cartesian(ylim = c(0, max(0.6, max(F1 + F2) + 0.05))) +
  labs(x = "Time (Years)",
       y = "Cumulative incidence") + theme_plot

# Plot 2 - CIFs by treatment
df3 <- do.call(rbind, lapply(c("LTG", "CBZ"), function(trt) {
  do.call(rbind, lapply(1:2, function(k) {
    obj <- cif_trat[[paste(trt, k)]]
    t <- sort(unique(c(0, obj$time, t_max)))
    data.frame(time = t, cif = get_cif(obj, t),
               treatment = trt, cause = paste("Cause", k))
  }))
}))

df3$treatment <- factor(df3$treatment, levels = c("LTG", "CBZ"))
df3$cause <- factor(df3$cause, levels = c("Cause 1", "Cause 2"))

p3 <- ggplot(df3, aes(time, cif, linetype = treatment)) +
  geom_step(color = "black", linewidth = 0.4) +
  facet_wrap(~ cause, nrow = 1) +
  scale_linetype_manual(values = c("LTG" = "solid", "CBZ" = "longdash")) +
  scale_x_continuous(breaks = seq(0, ceiling(t_max), 2),
                     limits = c(0, t_max),
                     expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(0, 1, 0.1)) +
  coord_cartesian(ylim = c(0, max(0.4, max(df3$cif) + 0.04))) +
  labs(x = "Time (Years)", y = "Cumulative incidence") + theme_plot

p_final <- gridExtra::arrangeGrob(p1, p3, ncol = 2, widths = c(1.1, 2))
grid::grid.newpage()
grid::grid.draw(p_final)

ggsave("plots/CIF_intro.pdf", plot = p_final,
       width = 10, height = 3.7, units = "in", device = "pdf")


## Analyzing the characteristics of the biomarkers
## for the poisson, E(Y) = Var(Y)
mean(epileptic.l$anxiety, na.rm = TRUE);var(epileptic.l$anxiety, na.rm = TRUE)
mean(epileptic.l$aep, na.rm = TRUE);var(epileptic.l$aep,na.rm = TRUE) # breaks the assumption
mean(epileptic.l$depress, na.rm = TRUE);var(epileptic.l$depress, na.rm = TRUE)

## 3. [Inla estimation of the survival with separate cause-specific Gompertz models]
prior_alpha <- list(hyper = list(alpha = list(param = c(0, 0.01))))
## Cause 1
survpart1 <- inla(inla.surv(with.time, event1) ~ trt,
                  data = epileptic.s, 
                  family = "dgompertzsurv",
                  control.inla = list(cmin = 0),
                  control.compute = list(config = TRUE),
                  control.family = prior_alpha, 
                  verbose = TRUE)

survpart1$summary.fixed
survpart1$summary.hyperpar ## defective model

## Cause 2
survpart2 <- inla(inla.surv(with.time, event2) ~ trt,
                  data = epileptic.s,
                  family = "dgompertzsurv",
                  control.inla = list(cmin = 0),
                  control.compute = list(config = TRUE),
                  control.family = prior_alpha,
                  verbose = TRUE)

survpart2$summary.fixed
survpart2$summary.hyperpar ## defective model


## 4. [Fitting two longitudinal biomarkers]
## (2L) anxiety & depress and 2 competing causes

## Competing-risk survival submodels
shared_longCR <- joint(formSurv = list(inla.surv(with.time, event1) ~ trt, # Cause 1
                                       inla.surv(with.time, event2) ~ trt), # Cause 2 
                       dataSurv = epileptic.s,
                       basRisk = c("dgompertzsurv", "dgompertzsurv"),
                       formLong = list(anxiety ~ time + trt + (1 + time | id),
                                       depress ~ time + trt + (1 + time | id)),
                       family = c("poisson", "poisson"),
                       dataLong = epileptic.l, id = "id", timeVar = "time",
                       assoc = list(c("SRE_ind", "SRE_ind"), c("SRE_ind", "SRE_ind")),
                       corLong = T, run = F, 
                       control = list(int.strategy = "eb", cfg = T, 
                                      priorSRE_ind = list(mean = 0, prec = 1),
                                      priorFixed = list(mean.intercept = 0, prec.intercept = 0.01,
                                                        mean = 0, prec = 0.01)))


## Fit competing-risk joint model
init.time <- Sys.time()
modLSCR <- joint.run(shared_longCR)
end.time <- Sys.time()
end.time - init.time #1.13min

SDC <- summary(modLSCR, sdcor = TRUE)$ReffList[[1]];SDC
modLSCR_CIF <- modLSCR
class(modLSCR) = "inla"

## summary of the model
modLSCR$summary.fixed
modLSCR$summary.hyperpar
SDC

summary(modLSCR, sdcor = T)

# Table article
par_fixed <- modLSCR$summary.fixed
par_hiper <- modLSCR$summary.hyperpar
columns_names <- c("mean", "sd", "0.025quant", "0.975quant")
names_model <- c(
  # Cause 1
  "alpha parameter for dGompertz-surv[3]", "Intercept_S1",
  "Beta for SRE_Intercept_L1_S1", "Beta for SRE_time_L1_S1",
  "Beta for SRE_Intercept_L2_S1", "Beta for SRE_time_L2_S1",
  "trtLTG_S1",
  # Cause 2
  "alpha parameter for dGompertz-surv[4]", "Intercept_S2",
  "Beta for SRE_Intercept_L1_S2", "Beta for SRE_time_L1_S2",
  "Beta for SRE_Intercept_L2_S2", "Beta for SRE_time_L2_S2",
  "trtLTG_S2",
  # Longitudinal - Anxiety
  "Intercept_L1", "time_L1", "trtLTG_L1",
  # Longitudinal - Depression
  "Intercept_L2", "time_L2", "trtLTG_L2")

## 3. Extract each parameter
get_line <- function(name){
  if(name %in% rownames(par_fixed)){
    return(as.numeric(par_fixed[name, columns_names]))
  }
  if(name %in% rownames(par_hiper)){
    return(as.numeric(par_hiper[name, columns_names]))
  }
  stop(paste("Parameter not found:", name))
}

table_model <- t(vapply(names_model, get_line, numeric(4)))
colnames(table_model) <- columns_names

# The SDC matrix contains:
# Rows 1:4  = standard deviations
# Rows 5:10 = correlations
SDC <- as.matrix(SDC)
stopifnot(nrow(SDC) == 10)
stopifnot(all(columns_names %in% colnames(SDC)))
table_random <- SDC[, columns_names, drop = FALSE]
result_table <- rbind(table_model, table_random)
stopifnot(nrow(result_table) == 30)
parameters <- c(
  # Cause 1
  "$\\alpha_1$", "$\\gamma_{0,1}$",
  "$\\gamma_{01,1}$","$\\gamma_{11,1}$",
  "$\\gamma_{02,1}$","$\\gamma_{12,1}$",
  "$\\psi_1$",
  # Cause 2
  "$\\alpha_2$","$\\gamma_{0,2}$",
  "$\\gamma_{01,2}$","$\\gamma_{11,2}$",
  "$\\gamma_{02,2}$","$\\gamma_{12,2}$",
  "$\\psi_2$",
  # Longitudinal
  "$\\beta_{01}$","$\\beta_{11}$",
  "$\\beta_{21}$","$\\beta_{02}$",
  "$\\beta_{12}$","$\\beta_{22}$",
  # Standard deviations
  "$\\sigma_{b01}$","$\\sigma_{b11}$",
  "$\\sigma_{b02}$","$\\sigma_{b12}$",
  # Correlations
  "$\\rho_{b01,b11}$","$\\rho_{b01,b02}$",
  "$\\rho_{b01,b12}$","$\\rho_{b11,b02}$",
  "$\\rho_{b11,b12}$","$\\rho_{b02,b12}$")

table_RC <- data.frame(Parameter = parameters,
                       Mean = sprintf("%.3f", result_table[, "mean"]),
                       SD = sprintf("%.3f", result_table[, "sd"]),
                       CI95 = sprintf("(%.3f; %.3f)",
                                      result_table[, "0.025quant"],
                                      result_table[, "0.975quant"]),
                       check.names = FALSE)
print(table_RC, row.names = FALSE)

#Latex
knitr::kable(table_RC, format = "latex",
             booktabs = TRUE, escape = FALSE,
             col.names = c("Parameter", "Mean", "SD", "95\\% CI"),
             caption = paste("Posterior mean, posterior standard deviation (SD)",
                             "and 95% credible interval (CI) for the competing",
                             "risks joint model with two longitudinal biomarkers."))
#write.csv(table_RC, "Table_RC.csv", row.names = FALSE)


## 5. [Refitting for posterior sampling]
refitCR <- shared_longCR
refitCR$.args$control.inla$int.strategy <- "ccd"
refitCR$.args$control.compute$config <- TRUE

init.time2 <- Sys.time()
refitCR <- inla.rerun(refitCR)
end.time2 <- Sys.time()
end.time2 - init.time2 #2h35

length(refitCR$misc$configs)
length(refitCR$misc$configs$config)
#str(refitCR$misc$configs$config[[1]])

refitCR$summary.fixed
refitCR$summary.hyperpar
refitCR$size.random
names(refitCR)

#save(refitCR, file = "refitCR.RData")
load("refitCR.RData")

## 6. [Posterior samples]
set.seed(123)
ns <- 1000
samples_post <- inla.posterior.sample(ns, refitCR)

names(samples_post[[1]]$hyperpar) ## parametros random
## example of the 20-th sample
samples_post[[20]]$hyperpar
samples_post[[20]]$latent


## 7. [Identify the survival linear predictors]
get_latent_component <- function(sample, fit, tag){
  contents <- fit$misc$configs$contents
  pos <- which(as.character(contents$tag) == tag)
  if(length(pos) != 1){
    stop(paste("Could not uniquely identify latent component:", tag))}
  idx <- seq.int(from = contents$start[pos], length.out = contents$length[pos])
  as.numeric(sample$latent[idx])
}

Yjoint <- refitCR$.args$data$Yjoint ## Identify rows belonging to S1 and S2

# Longitudinal outcomes are likelihoods 1 and 2.
# [[1]] = anxiety
# [[2]] = depression
# [[3]] = survival cause 1
# [[4]] = survival cause 2
idx_S1 <- which(!is.na(Yjoint[[3]]$time))
idx_S2 <- which(!is.na(Yjoint[[4]]$time))

n_subjects <- nrow(epileptic.s)
(length(idx_S1) == n_subjects)
(length(idx_S2) == n_subjects)

## Check correct survival-time reconstruction
time_S1 <- ifelse(Yjoint[[3]]$event[idx_S1] == 1,
                  Yjoint[[3]]$time[idx_S1],
                  Yjoint[[3]]$lower[idx_S1])
time_S2 <- ifelse(Yjoint[[4]]$event[idx_S2] == 1,
                  Yjoint[[4]]$time[idx_S2],
                  Yjoint[[4]]$lower[idx_S2])

stopifnot(isTRUE(all.equal(as.numeric(time_S1), as.numeric(epileptic.s$with.time))))
stopifnot(isTRUE(all.equal(as.numeric(time_S2), as.numeric(epileptic.s$with.time))))


## Identify alpha_1 and alpha_2
alpha_names <- grep("alpha parameter.*dGompertz",
                    names(samples_post[[1]]$hyperpar),
                    value = T)
alpha_names
alpha1_name <- grep("\\[3\\]$", alpha_names, value = T)

alpha2_name <- grep("\\[4\\]$", alpha_names, value = T)

alpha1_name
alpha2_name

## Treatment groups
id_LTG <- which(epileptic.s$trt == "LTG")
id_CBZ <- which(epileptic.s$trt == "CBZ")

## Matrices for posterior cure probabilities
# Cause 1
matp1_LTG <- matrix(NA, nrow = length(id_LTG), ncol = ns)
matp1_CBZ <- matrix(NA, nrow = length(id_CBZ), ncol = ns)
# Cause 2
matp2_LTG <- matrix(NA, nrow = length(id_LTG), ncol = ns)
matp2_CBZ <- matrix(NA, nrow = length(id_CBZ), ncol = ns)

## Global cure probability
matp_global_LTG <- matrix(NA, nrow = length(id_LTG), ncol = ns)
matp_global_CBZ <- matrix(NA, nrow = length(id_CBZ), ncol = ns)


## Eta and alpha for later CIF computation
eta1_post <- matrix(NA, nrow = n_subjects, ncol = ns)
eta2_post <- matrix(NA, nrow = n_subjects, ncol = ns)

vals_alpha1 <- numeric(ns)
vals_alpha2 <- numeric(ns)


## 8. [Cause-specific cure probabilities]
for(s in 1:ns){
  s_alpha1 <- samples_post[[s]]$hyperpar[alpha1_name]
  s_alpha2 <- samples_post[[s]]$hyperpar[alpha2_name]
 
  predictor_s <- get_latent_component(samples_post[[s]], refitCR, "Predictor")
  
  # Cause-specific survival predictors
  eta1 <- predictor_s[idx_S1]
  eta2 <- predictor_s[idx_S2]
  eta1_post[, s] <- eta1
  eta2_post[, s] <- eta2
  vals_alpha1[s] <- s_alpha1
  vals_alpha2[s] <- s_alpha2
  
  ## Cure for cause
  if(s_alpha1 < 0){
    p1 <- exp(exp(eta1)/s_alpha1)
  } else {
    p1 <- rep(0, n_subjects) #no cure
  }
  
  if(s_alpha2 < 0){
    p2 <- exp(exp(eta2)/s_alpha2)
  } else {
    p2 <- rep(0, n_subjects) #no cure
  }
  
  ## Global cure
  if(s_alpha1 < 0 && s_alpha2 < 0){
    p_global <- exp(exp(eta1)/s_alpha1 + exp(eta2)/s_alpha2)
  } else {
    p_global <- rep(0, n_subjects)
  }
  
  ## Cause specific probabilities
  matp1_LTG[, s] <- p1[id_LTG]
  matp1_CBZ[, s] <- p1[id_CBZ]
  matp2_LTG[, s] <- p2[id_LTG]
  matp2_CBZ[, s] <- p2[id_CBZ]
  
  ## Global probabilities
  matp_global_LTG[, s] <- p_global[id_LTG]
  matp_global_CBZ[, s] <- p_global[id_CBZ]
}

mean(vals_alpha1 < 0) # alpha<0 for all samples for cause 1
mean(vals_alpha2 < 0) # alpha<0 for all samples for cause 2
quantile(vals_alpha1, c(0.025, 0.5, 0.975))
quantile(vals_alpha2, c(0.025, 0.5, 0.975))

## 9. [Individual posterior cure estimates]
# Cause 1 - LTG
rowMeans(matp1_LTG)
# Cause 1 - CBZ
rowMeans(matp1_CBZ)
# Cause 2 - LTG
rowMeans(matp2_LTG)
# Cause 2 - CBZ
rowMeans(matp2_CBZ)

## 10. [Group-average cure probabilities]
group_cure_summary <- function(mat){
  post_group_mean <- colMeans(mat)
  c(mean = mean(post_group_mean),
    sd = sd(post_group_mean),
    q025 = unname(quantile(post_group_mean, 0.025)),
    median = unname(quantile(post_group_mean, 0.50)),
    q975 = unname(quantile(post_group_mean, 0.975)))
}

cure_summary <- rbind(
  Cause1_LTG = group_cure_summary(matp1_LTG),
  Cause1_CBZ = group_cure_summary(matp1_CBZ),
  Cause2_LTG = group_cure_summary(matp2_LTG),
  Cause2_CBZ = group_cure_summary(matp2_CBZ),
  Global_LTG = group_cure_summary(matp_global_LTG),
  Global_CBZ = group_cure_summary(matp_global_CBZ))

round(cure_summary, 3)

## 11. [Global cure probabilities]
matp1_all <- matrix(NA, nrow = n_subjects, ncol = ns)
matp2_all <- matrix(NA, nrow = n_subjects, ncol = ns)
matp_global_all <- matrix(NA, nrow = n_subjects, ncol = ns)

matp1_all[id_LTG, ] <- matp1_LTG
matp1_all[id_CBZ, ] <- matp1_CBZ

matp2_all[id_LTG, ] <- matp2_LTG
matp2_all[id_CBZ, ] <- matp2_CBZ

matp_global_all[id_LTG, ] <- matp_global_LTG
matp_global_all[id_CBZ, ] <- matp_global_CBZ

cure_summary_all <- rbind(
  Cause1_All = group_cure_summary(matp1_all),
  Cause2_All = group_cure_summary(matp2_all),
  Global_All = group_cure_summary(matp_global_all))

round(cure_summary_all, 3)

## 12. [Individual cure plots]
plot_idcure <- function(mat, colhline, title = ""){
  credibility <- t(apply(mat, 1, quantile, probs = c(0.025, 0.975)))
  data_cure <- data.frame(id = 1:nrow(mat),
                          cure_mean = rowMeans(mat),
                          cure_lower = credibility[, 1],
                          cure_upper = credibility[, 2])
  mean_cure_mean <- mean(data_cure$cure_mean)
  p <- ggplot(data_cure, aes(x = id, y = cure_mean)) +
    geom_errorbar(aes(ymin = cure_lower, ymax = cure_upper),
                  color = "grey50", width = 0.2) +
    geom_point(size = 1.1) +
    geom_hline(yintercept = mean_cure_mean,
               color = colhline, linewidth = 0.6) +
    labs(x = "Subject", y = "Cause-specific probability of cure", title = title) +
    coord_cartesian(ylim = c(0, 1)) +
    theme_bw()
  return(p)
}


## Cause 1
(plot1_ltg <- plot_idcure(mat = matp1_LTG, colhline = "steelblue", title = "Cause 1 - LTG"))
(plot1_cbz <-plot_idcure(mat = matp1_CBZ, colhline = "darkred", title = "Cause 1 - CBZ"))

## Cause 2
(plot2_ltg <-plot_idcure(mat = matp2_LTG, colhline = "steelblue", title = "Cause 2 - LTG"))
(plot2_cbz <-plot_idcure(mat = matp2_CBZ, colhline = "darkred", title = "Cause 2 - CBZ"))

## Global cure
(plotg_ltg <-plot_idcure(mat = matp_global_LTG, colhline = "steelblue", title = "Global cure - LTG"))
(plotg_cbz <-plot_idcure(mat = matp_global_CBZ, colhline = "darkred", title = "Global cure - CBZ"))

## For all subjects
(plot1_all <-plot_idcure(matp1_all, colhline = "black", title = "Cause 1 - All subjects"))
(plot2_all <-plot_idcure(matp2_all, colhline = "black", title = "Cause 2 - All subjects"))
(plotg_all <-plot_idcure(matp_global_all, colhline = "black", title = "Global cure - All subjects"))

(plot_cure <- grid.arrange(plot1_ltg, plot2_ltg, plotg_ltg,
                           plot1_cbz, plot2_cbz, plotg_cbz,
                           plot1_all, plot2_all, plotg_all,
                           nrow = 3))

ggsave("plots/cure.pdf", plot = plot_cure,
       width = 10, height = 10, units = "in", device = "pdf")


## 13. Model-based cumulative incidence
RUN_MODEL_CIF <- T
if(RUN_MODEL_CIF){
  ## Gompertz cumulative hazard multiplier
  G_gompertz <- function(alpha, t){
    if(abs(alpha) < 1e-8){
      return(t)
    }
    expm1(alpha*t)/alpha
  }
  ## Cumulative integral (trapezoidal)
  cumtrapz <- function(time, density){
    delta_time <- diff(time)
    mean_density <-(head(density, -1) + tail(density, -1))/2
    area <- delta_time*mean_density
    c(0, cumsum(area))
  }
  
  ## Time grid
  t_grid <- seq(0, max(epileptic.s$with.time), length.out = 150)
  
  ## Posterior CIF curves for one group
  calculate_group_CIF <- function(ids, eta1_post, eta2_post, alpha1, alpha2, time_grid){
    nsamp <- ncol(eta1_post)
    CIF1 <- matrix(NA, nrow = length(time_grid), ncol = nsamp)
    CIF2 <- matrix(NA, nrow = length(time_grid), ncol = nsamp)
    for(s in 1:nsamp){
      mu1 <- exp(eta1_post[ids, s])
      mu2 <- exp(eta2_post[ids, s])
      G1 <- G_gompertz(alpha1[s], time_grid)
      G2 <- G_gompertz(alpha2[s], time_grid)
      ## Individual x time matrices
      H1 <- outer(mu1, G1)
      H2 <- outer(mu2, G2)
      S <- exp(-H1 - H2)
      h1 <- outer(mu1, exp(alpha1[s]*time_grid))
      h2 <- outer(mu2, exp(alpha2[s]*time_grid))
      density1 <- colMeans(S*h1)
      density2 <- colMeans(S*h2)
      CIF1[, s] <- cumtrapz(time_grid, density1)
      CIF2[, s] <- cumtrapz(time_grid, density2)
    }
        list(cause1 = CIF1, cause2 = CIF2)
  }
  ## CIF by treatment
  CIF_LTG <- calculate_group_CIF(ids = id_LTG, time_grid = t_grid,
                                 eta1_post = eta1_post, eta2_post = eta2_post, 
                                 alpha1 = vals_alpha1, alpha2 = vals_alpha2)
  CIF_CBZ <- calculate_group_CIF(ids = id_CBZ, time_grid = t_grid,
                                 eta1_post = eta1_post, eta2_post = eta2_post, 
                                 alpha1 = vals_alpha1, alpha2 = vals_alpha2)
  ## Overall CIF
  id_ALL <- seq_len(nrow(epileptic.s))
  CIF_ALL <- calculate_group_CIF(ids = id_ALL, time_grid = t_grid,
                                 eta1_post = eta1_post, eta2_post = eta2_post,
                                 alpha1 = vals_alpha1, alpha2 = vals_alpha2)
  ## Posterior summary
  summarize_curve <- function(mat, time){
    data.frame(time = time, mean =rowMeans(mat),
               lower =apply(mat, 1, quantile, probs = 0.025),
               median = apply(mat, 1, quantile, probs = 0.50),
               upper = apply(mat, 1, quantile, probs = 0.975))
  }
  ## Treatment-specific summaries
  CIF1_LTG_df <- summarize_curve(CIF_LTG$cause1, t_grid)
  CIF2_LTG_df <- summarize_curve(CIF_LTG$cause2, t_grid)
  CIF1_CBZ_df <- summarize_curve(CIF_CBZ$cause1, t_grid)
  CIF2_CBZ_df <- summarize_curve(CIF_CBZ$cause2, t_grid)
  ## Overall summaries
  CIF1_ALL_df <- summarize_curve(CIF_ALL$cause1, t_grid)
  CIF2_ALL_df <- summarize_curve(CIF_ALL$cause2, t_grid)
  
  ## Nonparametric empirical CIF by treatment
  cif_np <- cmprsk::cuminc(ftime = epileptic.s$with.time, fstatus = epileptic.s$with.status,
                           group = epileptic.s$trt, cencode = 0)
  ## Overall nonparametric empirical CIF
  cif_all <- cmprsk::cuminc(ftime   = epileptic.s$with.time, fstatus = epileptic.s$with.status,
                            cencode = 0)
  
  ## Extracting empirical CIF
  extract_cif_curve <- function(obj, curve_name){
    if(!curve_name %in% names(obj)){
      stop(paste("Curve", curve_name, "not found. Available curves:",
                 paste(names(obj), collapse = ", ")))
    }
    data.frame(time = obj[[curve_name]]$time, est  = obj[[curve_name]]$est)
  }
  
  ## Empirical CIF by treatment
  cif_np_LTG_1 <- extract_cif_curve(cif_np, "LTG 1")
  cif_np_LTG_2 <- extract_cif_curve(cif_np, "LTG 2")
  cif_np_CBZ_1 <- extract_cif_curve(cif_np, "CBZ 1")
  cif_np_CBZ_2 <- extract_cif_curve(cif_np, "CBZ 2")
  ## Overall empirical CIF
  cif_all_1 <- extract_cif_curve(cif_all, "1 1")
  cif_all_2 <- extract_cif_curve(cif_all, "1 2")
  
  ## CIF plot
  make_CIF_plot <- function(model_df, empirical_df, title){
    ggplot(model_df, aes(x = time, y = mean)) +
      geom_ribbon(aes(ymin = lower, ymax = upper, fill = "95% credible interval"),
                  alpha = 0.20) +
      ## Model-based posterior CIF
      geom_line(aes(color = "Model-based CIF", linetype = "Model-based CIF"),
                linewidth = 0.8) +
      ## Empirical CIF
      geom_step(data = empirical_df,
                aes(x = time, y = est, color = "Empirical CIF", linetype = "Empirical CIF"),
                inherit.aes = FALSE, linewidth = 0.8) +
      scale_color_manual(name = NULL, values = c("Model-based CIF" = "black", "Empirical CIF" = "red"),
                         breaks = c("Model-based CIF", "Empirical CIF")) +
      scale_linetype_manual(name = NULL, values = c("Model-based CIF" = "solid",
                                                    "Empirical CIF" = "dashed"),
                            breaks = c("Model-based CIF", "Empirical CIF")) +
      ## Credible interval
      scale_fill_manual(name = NULL, values = c("95% credible interval" = "grey60")) +
      labs(x = "Time (Years)", y = "Cumulative incidence", title = title) +
      coord_cartesian(ylim = c(0, 0.4)) +
      theme_bw() +
      theme(plot.title = element_text(hjust = 0.5), 
            legend.position = "top",
            legend.box = "horizontal",
            legend.margin = margin(t = 5, r = 5, b = 5, l = 5))
  }
  ## Overall plots
  plot1_ALL <- make_CIF_plot(model_df = CIF1_ALL_df, empirical_df = cif_all_1,
                             title = "Cause 1 - Overall")
  plot2_ALL <- make_CIF_plot(model_df = CIF2_ALL_df, empirical_df = cif_all_2,
                             title = "Cause 2 - Overall")
  ## LTG plots
  plot1_LTG <- make_CIF_plot(model_df = CIF1_LTG_df, empirical_df = cif_np_LTG_1,
                             title = "Cause 1 - LTG")
  plot2_LTG <- make_CIF_plot(model_df = CIF2_LTG_df, empirical_df = cif_np_LTG_2,
                             title = "Cause 2 - LTG")
  ## CBZ plots
  plot1_CBZ <- make_CIF_plot(model_df = CIF1_CBZ_df, empirical_df = cif_np_CBZ_1,
                             title = "Cause 1 - CBZ")
  plot2_CBZ <- make_CIF_plot(model_df = CIF2_CBZ_df, empirical_df = cif_np_CBZ_2,
                             title = "Cause 2 - CBZ")
  ## Extract one common legend
  get_legend <- function(plot){
    plot_grob <- ggplotGrob(plot + theme(legend.position = "top"))
    legend_index <- which(sapply(plot_grob$grobs, function(x) x$name) == "guide-box")
    plot_grob$grobs[[legend_index]]
  }
  common_legend <- get_legend(plot1_ALL)
  plot1_ALL <- plot1_ALL + theme(legend.position = "none")
  plot2_ALL <- plot2_ALL + theme(legend.position = "none")
  plot1_LTG <- plot1_LTG + theme(legend.position = "none")
  plot2_LTG <- plot2_LTG + theme(legend.position = "none")
  plot1_CBZ <- plot1_CBZ + theme(legend.position = "none")
  plot2_CBZ <- plot2_CBZ + theme(legend.position = "none")
  
  plots_grid <- gridExtra::arrangeGrob(plot1_ALL, plot1_LTG, plot1_CBZ,
                                       plot2_ALL, plot2_LTG, plot2_CBZ, ncol = 3)
  (plot_final <- gridExtra::grid.arrange(common_legend, plots_grid, ncol = 1,
                                         heights = c(0.08,1)))
}

ggsave("plots/CIF_final.pdf", plot = plot_final,
       width = 10, height = 6, units = "in", device = "pdf")

## Checking CIFs and Global Cure 
# Verify F1(t) + F2(t) + S(t) = 1 at all time points
check_CIF <- function(ids, eta1_post, eta2_post, alpha1, alpha2, time_grid, CIF1, CIF2){
  ns <- ncol(eta1_post)
  error <- numeric(ns)
  S_final <- numeric(ns)
  for(s in seq_len(ns)){
    mu1 <- exp(eta1_post[ids, s])
    mu2 <- exp(eta2_post[ids, s])
    G1 <- G_gompertz(alpha1[s], time_grid)
    G2 <- G_gompertz(alpha2[s], time_grid)
    S_mean <- colMeans(exp(-outer(mu1, G1) - outer(mu2, G2)))
    error[s] <- max(abs(CIF1[, s] + CIF2[, s] + S_mean - 1))
    S_final[s] <- tail(S_mean, 1)
  }
  list(max_error = max(error), S_final = S_final)
}

# Check identity for all subjects, times and posterior samples
check <- check_CIF(
  ids = seq_len(nrow(eta1_post)),
  eta1_post = eta1_post, eta2_post = eta2_post,
  alpha1 = vals_alpha1, alpha2 = vals_alpha2,
  time_grid = t_grid,
  CIF1 = CIF_ALL$cause1, CIF2 = CIF_ALL$cause2
)

# CIFs, survival and global cure
F1_final <- CIF_ALL$cause1[nrow(CIF_ALL$cause1), ]
F2_final <- CIF_ALL$cause2[nrow(CIF_ALL$cause2), ]
S_final <- check$S_final
P_global_cure <- colMeans(matp_global_all)

results <- c(CIF1_final = mean(F1_final), CIF2_final = mean(F2_final),
             CIF_total_final = mean(F1_final + F2_final),
             S_final = mean(S_final),
             Global_cure_at_infinity = mean(P_global_cure),
             Failures_after_final_time = mean(S_final - P_global_cure))
print(round(results, 4))

# Numerical integration error
cat("\nMaximum identity error:", check$max_error, "\n")

# Verify individual global cure identity
cure_error <- max(abs(matp_global_all - matp1_all * matp2_all))
cat("Global cure identity error:", cure_error, "\n")
