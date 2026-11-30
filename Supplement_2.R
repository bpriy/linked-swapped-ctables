library(parallel)
library(dplyr)
library(tidyr)
library(ggplot2)

# True parameters
p_z <- c(0.3, 0.4, 0.3)
p_xy <- c(0.7, 0.5, 0.3)
rho <- c(0.8, 0.9, 0.7)
p_y_marg <- sum(p_z * p_xy)
true_11 <- sum(p_z * p_xy * (rho + (1 - rho) * p_xy))

elapsed <- function(t0) {
 as.numeric(difftime(Sys.time(), t0, units = "secs"))
}

tab3d <- function(x, y, z, I = 2, J = 2, K = 3) {
 array(tabulate(x + (y - 1) * I + (z - 1) * I * J, I * J * K), c(I, J, K))
}

generate_population <- function(N = 5000) {
 z <- sample(1:3, N, replace = TRUE, prob = p_z)
 p <- p_xy[z]
 r <- rho[z]
 x <- as.integer(runif(N) < p)
 y <- ifelse(runif(N) < r, x, as.integer(runif(N) < p))
 data.frame(Z = z, X = x, Y = y)
}

# Within-stratum swapping and then across-stratum mismatch error
perturb_data <- function(dat, s, alpha) {
 n <- nrow(dat)
 y_tilde <- dat$Y
 for (z in 1:3) {
  idx <- which(dat$Z == z)
  sw <- idx[rbinom(length(idx), 1, s) == 1]
  if (length(sw) > 0) {
   y_tilde[sw] <- as.integer(runif(length(sw)) < p_xy[z])
  }
 }
 y_star <- y_tilde
 mis <- rbinom(n, 1, alpha) == 1
 if (any(mis)) {
  y_star[mis] <- as.integer(runif(sum(mis)) < p_y_marg)
 }
 dat$Y <- y_star
 dat
}

# Plug-in P_ind and attenuated P_tilde_CI from 3-way counts
get_plugins <- function(C_xyz) {
 C <- apply(C_xyz, 1:2, sum)
 n <- sum(C)
 P_ind <- outer(rowSums(C) / n, colSums(C) / n)
 
 P_ci <- matrix(0, nrow(C), ncol(C))
 for (k in 1:dim(C_xyz)[3]) {
  sl <- C_xyz[, , k]
  nk <- sum(sl)
  if (nk > 0) P_ci <- P_ci + outer(rowSums(sl) / nk, colSums(sl) / n)
 }
 list(C = C, P_ind = P_ind, P_ci = P_ci)
}

# EM for mixture modeling
fit_mix_em <- function(C, w1, bg, tol = 1e-8, maxit = 2000) {
 theta <- matrix(1 / length(C), nrow(C), ncol(C))
 pos <- C > 0
 ll_old <- sum(C[pos] * log(w1 * theta[pos] + bg[pos]))
 
 for (it in 1:maxit) {
  tau <- matrix(0, nrow(C), ncol(C))
  tau[pos] <- (w1 * theta[pos]) / (w1 * theta[pos] + bg[pos])
  C_hat <- C * tau
  theta <- C_hat / sum(C_hat)
  
  ll_new <- sum(C[pos] * log(w1 * theta[pos] + bg[pos]))
  if (abs(ll_new - ll_old) < tol) break
  ll_old <- ll_new
 }
 list(theta = theta, iters = it)
}

# Delta-method asymptotic covariance of theta_hat
asymp_vcov <- function(C_xyz, w1, w2, w3) {
 n <- sum(C_xyz)
 d <- dim(C_xyz)
 I <- d[1]; J <- d[2]
 q <- C_xyz / n
 
 qx <- apply(q, 1, sum)
 qy <- apply(q, 2, sum)
 qz <- apply(q, 3, sum)
 qxz <- apply(q, c(1, 3), sum)
 qyz <- apply(q, c(2, 3), sum)
 
 nz <- which(q > 0, arr.ind = TRUE)
 q_nz <- q[nz]
 G <- matrix(0, I * J, nrow(nz))
 
 for (m in 1:nrow(nz)) {
  a <- nz[m, 1]; b <- nz[m, 2]; k <- nz[m, 3]
  Gm <- matrix(0, I, J)
  Gm[a, b] <- 1
  if (w2 != 0) {
   px_k <- qxz[, k] / qz[k]
   py_k <- qyz[, k] / qz[k]
   Gm[a, ] <- Gm[a, ] - w2 * py_k
   Gm[, b] <- Gm[, b] - w2 * px_k
   Gm <- Gm + w2 * outer(px_k, py_k)
  }
  if (w3 != 0) {
   Gm[a, ] <- Gm[a, ] - w3 * qy
   Gm[, b] <- Gm[, b] - w3 * qx
  }
  G[, m] <- as.vector(Gm / w1)
 }
 
 Phi <- G - as.vector(G %*% q_nz)
 V <- (Phi %*% (t(Phi) * q_nz)) / n
 list(vcov = V, se = matrix(sqrt(diag(V)), I, J))
}

# Multinomial bootstrap standard error for theta_11
boot_se <- function(C_xyz, s, alpha, B = 200) {
 n <- sum(C_xyz)
 d <- dim(C_xyz)
 w1 <- (1 - alpha) * (1 - s)
 w2 <- s
 w3 <- alpha * (1 - s)
 
 draws <- rmultinom(B, size = n, prob = as.vector(C_xyz) / n)
 est <- numeric(B)
 for (b in 1:B) {
  pl <- get_plugins(array(draws[, b], dim = d))
  est[b] <- fit_mix_em(pl$C, w1, w2 * pl$P_ci + w3 * pl$P_ind)$theta[2, 2]
 }
 sd(est)
}

run_sim_iteration <- function(iter, s, alpha, N = 5000, B = 200) {
 dat_true <- generate_population(N)
 C_xyz_true <- tab3d(dat_true$X + 1, dat_true$Y + 1, dat_true$Z)
 
 dat_obs <- perturb_data(dat_true, s, alpha)
 C_xyz_obs <- tab3d(dat_obs$X + 1, dat_obs$Y + 1, dat_obs$Z)
 
 gamma <- alpha + s - alpha * s
 w1 <- (1 - alpha) * (1 - s)
 w2 <- s
 w3 <- alpha * (1 - s)
 
 t0 <- Sys.time()
 C_true <- apply(C_xyz_true, 1:2, sum)
 Oracle_11 <- C_true[2, 2] / N
 Oracle_SE <- sqrt(Oracle_11 * (1 - Oracle_11) / N)
 Time_Oracle <- elapsed(t0)
 
 t0 <- Sys.time()
 C_obs <- apply(C_xyz_obs, 1:2, sum)
 Naive_11 <- C_obs[2, 2] / N
 Naive_SE <- sqrt(Naive_11 * (1 - Naive_11) / N)
 Time_Naive <- elapsed(t0)
 
 t0 <- Sys.time()
 C_pl <- apply(C_xyz_obs, 1:2, sum)
 P_ind_pl <- outer(rowSums(C_pl) / N, colSums(C_pl) / N)
 Plain_11 <- fit_mix_em(C_pl, 1 - alpha, alpha * P_ind_pl)$theta[2, 2]
 Plain_SE <- asymp_vcov(array(C_pl, c(2, 2, 1)), 1 - alpha, 0, alpha)$se[2, 2]
 Time_Plain <- elapsed(t0)
 
 t0 <- Sys.time()
 C_co <- apply(C_xyz_obs, 1:2, sum)
 P_ind_co <- outer(rowSums(C_co) / N, colSums(C_co) / N)
 Corr_11 <- fit_mix_em(C_co, 1 - gamma, gamma * P_ind_co)$theta[2, 2]
 Corr_SE <- asymp_vcov(array(C_co, c(2, 2, 1)), 1 - gamma, 0, gamma)$se[2, 2]
 Time_Corr <- elapsed(t0)
 
 t0 <- Sys.time()
 pl <- get_plugins(C_xyz_obs)
 Prop_11 <- fit_mix_em(pl$C, w1, w2 * pl$P_ci + w3 * pl$P_ind)$theta[2, 2]
 t_em <- elapsed(t0)
 
 t0 <- Sys.time()
 Prop_SE_A <- asymp_vcov(C_xyz_obs, w1, w2, w3)$se[2, 2]
 Time_PropA <- t_em + elapsed(t0)
 
 t0 <- Sys.time()
 Prop_SE_B <- boot_se(C_xyz_obs, s, alpha, B = B)
 Time_PropB <- t_em + elapsed(t0)
 
 cov95 <- function(est, se) as.integer(abs(true_11 - est) <= 1.96 * se)
 
 data.frame(
  iter = iter, s = s, alpha = alpha, True_11 = true_11,
  Oracle_11 = Oracle_11, Oracle_Cov = cov95(Oracle_11, Oracle_SE),
  Naive_11 = Naive_11, Naive_Cov = cov95(Naive_11, Naive_SE),
  Plain_11 = Plain_11, Plain_Cov = cov95(Plain_11, Plain_SE),
  Corr_11 = Corr_11, Corr_Cov = cov95(Corr_11, Corr_SE),
  Prop_11 = Prop_11,
  PropA_Cov = cov95(Prop_11, Prop_SE_A),
  PropB_Cov = cov95(Prop_11, Prop_SE_B),
  Time_Oracle = Time_Oracle,
  Time_Naive = Time_Naive,
  Time_Plain = Time_Plain,
  Time_Corr = Time_Corr,
  Time_PropA = Time_PropA,
  Time_PropB = Time_PropB
 )
}

# Run simulation grid
params <- expand.grid(s = c(0.05, 0.15, 0.25), alpha = c(0.05, 0.10, 0.20))
params <- params[order(params$s, params$alpha), ]
M <- 1000
B <- 200

cl <- makeCluster(max(1, detectCores() - 1))
clusterSetRNGStream(cl, 2026)
clusterExport(cl, c("p_z", "p_xy", "rho", "p_y_marg", "true_11", "elapsed", "tab3d",
                    "generate_population", "perturb_data", "get_plugins",
                    "fit_mix_em", "asymp_vcov", "boot_se", "run_sim_iteration"))

results_list <- vector("list", nrow(params))
for (i in 1:nrow(params)) {
 sv <- params$s[i]
 av <- params$alpha[i]
 cat(sprintf("Grid %d/%d: s = %.2f, alpha = %.2f\n", i, nrow(params), sv, av))
 sim_out <- parLapply(cl, 1:M, function(iter, s_val, alpha_val, B_val) {
  run_sim_iteration(iter, s = s_val, alpha = alpha_val, N = 5000, B = B_val)
 }, s_val = sv, alpha_val = av, B_val = B)
 results_list[[i]] <- bind_rows(sim_out)
}
stopCluster(cl)

all_results <- bind_rows(results_list)

summary_table <- all_results %>%
 group_by(s, alpha) %>%
 summarize(
  Bias_Oracle = mean(Oracle_11 - True_11),
  Bias_Naive = mean(Naive_11 - True_11),
  Bias_Plain = mean(Plain_11 - True_11),
  Bias_Corr = mean(Corr_11 - True_11),
  Bias_Prop = mean(Prop_11 - True_11),
  RMSE_Oracle = sqrt(mean((Oracle_11 - True_11)^2)),
  RMSE_Naive = sqrt(mean((Naive_11 - True_11)^2)),
  RMSE_Plain = sqrt(mean((Plain_11 - True_11)^2)),
  RMSE_Corr = sqrt(mean((Corr_11 - True_11)^2)),
  RMSE_Prop = sqrt(mean((Prop_11 - True_11)^2)),
  Cov_Oracle = mean(Oracle_Cov),
  Cov_Naive = mean(Naive_Cov),
  Cov_Plain = mean(Plain_Cov),
  Cov_Corr = mean(Corr_Cov),
  Cov_PropA = mean(PropA_Cov),
  Cov_PropB = mean(PropB_Cov),
  Time_Oracle = mean(Time_Oracle),
  Time_Naive = mean(Time_Naive),
  Time_Plain = mean(Time_Plain),
  Time_Corr = mean(Time_Corr),
  Time_PropA = mean(Time_PropA),
  Time_PropB = mean(Time_PropB),
  .groups = "drop"
 )

print(summary_table, n = Inf, width = Inf)

# Figure S1
est_levels <- c(
 "Oracle",
 "Naive",
 "Plain Adj. EM",
 "Corr. Mismatch EM",
 "Proposed Mixture EM"
)

plot_data <- summary_table %>%
 rename(Cov_Prop = Cov_PropA) %>%
 select(s, alpha,
        Bias_Oracle, Bias_Naive, Bias_Plain, Bias_Corr, Bias_Prop,
        RMSE_Oracle, RMSE_Naive, RMSE_Plain, RMSE_Corr, RMSE_Prop,
        Cov_Oracle, Cov_Naive, Cov_Plain, Cov_Corr, Cov_Prop) %>%
 pivot_longer(
  cols = -c(s, alpha),
  names_to = c("Metric", "Estimator"),
  names_sep = "_"
 ) %>%
 mutate(
  Metric = factor(Metric,
                  levels = c("Bias", "RMSE", "Cov"),
                  labels = c("Bias", "RMSE", "Coverage Rate")),
  Estimator = factor(Estimator,
                     levels = c("Oracle", "Naive", "Plain", "Corr", "Prop"),
                     labels = est_levels),
  alpha_factor = factor(sprintf("%.2f", alpha))
 )

ref_lines <- data.frame(
 Metric = factor(c("Bias", "RMSE", "Coverage Rate"),
                 levels = c("Bias", "RMSE", "Coverage Rate")),
 yintercept = c(0, 0, 0.95)
)

cols <- c("grey50", "#D55E00", "#0072B2", "#009E73", "#CC79A7")
shps <- c(15, 16, 17, 18, 19)
ltys <- c("solid", "solid", "dashed", "dotdash", "solid")
lwds <- c(2.4, 0.8, 0.8, 0.8, 0.8)
alps <- c(0.35, 1, 1, 1, 1)
names(cols) <- names(shps) <- names(ltys) <- names(lwds) <- names(alps) <- est_levels

pd <- position_dodge(width = 0.05)

p <- ggplot(plot_data, aes(x = alpha_factor, y = value,
                           color = Estimator, shape = Estimator,
                           linetype = Estimator, linewidth = Estimator,
                           alpha = Estimator, group = Estimator)) +
 geom_hline(data = ref_lines, aes(yintercept = yintercept),
            color = "black", alpha = 0.3, linewidth = 0.7) +
 geom_line(position = pd) +
 geom_point(position = pd, size = 3, stroke = 0.9) +
 facet_grid(Metric ~ s, scales = "free_y",
            labeller = labeller(s = function(x) paste("Swap rate (s) =", x))) +
 labs(x = expression("Mismatch rate (" * italic(alpha) * ")"), y = NULL) +
 scale_color_manual(values = cols) +
 scale_shape_manual(values = shps) +
 scale_linetype_manual(values = ltys) +
 scale_linewidth_manual(values = lwds) +
 scale_alpha_manual(values = alps) +
 scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
 theme_bw(base_size = 12) +
 theme(
  strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.8),
  strip.text = element_text(face = "bold", size = 11),
  panel.grid = element_blank(),
  panel.border = element_rect(color = "black", linewidth = 0.8),
  legend.position = "bottom",
  legend.title = element_blank(),
  legend.key.width = unit(1.8, "cm"),
  legend.text = element_text(size = 10.5),
  axis.title.x = element_text(margin = margin(t = 10))
 )

ggsave("Simulation_Results.pdf", plot = p, width = 10.5, height = 8, dpi = 600)

# LaTeX Table 1
fmt_num <- function(x, d = 3) {
 sprintf(paste0("%.", d, "f"), ifelse(abs(x) < 0.5 * 10^(-d), 0, x))
}

fmt_time <- function(x) {
 ifelse(x < 0.0001, "$<$0.0001", sprintf("%.4f", x))
}

tab <- summary_table %>%
 arrange(s, alpha) %>%
 mutate(
  across(starts_with("Bias_"), ~ fmt_num(., 3)),
  across(starts_with("RMSE_"), ~ fmt_num(., 3)),
  across(starts_with("Cov_"), ~ fmt_num(., 2)),
  across(starts_with("Time_"), fmt_time)
 )

rows_top <- character(0)
rows_bot <- character(0)
cur_s <- -1
for (i in 1:nrow(tab)) {
 r <- tab[i, ]
 if (r$s != cur_s) {
  if (i > 1) {
   rows_top <- c(rows_top, "\\midrule")
   rows_bot <- c(rows_bot, "\\midrule")
  }
  s_lab <- sprintf("\\multirow{3}{*}{%.2f}", r$s)
  cur_s <- r$s
 } else {
  s_lab <- ""
 }
 rows_top <- c(rows_top, sprintf(
  "%s & %.2f & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
  s_lab, r$alpha,
  r$Bias_Oracle, r$Bias_Naive, r$Bias_Plain, r$Bias_Corr, r$Bias_Prop,
  r$RMSE_Oracle, r$RMSE_Naive, r$RMSE_Plain, r$RMSE_Corr, r$RMSE_Prop
 ))
 rows_bot <- c(rows_bot, sprintf(
  "%s & %.2f & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
  s_lab, r$alpha,
  r$Cov_Oracle, r$Cov_Naive, r$Cov_Plain, r$Cov_Corr, r$Cov_PropA, r$Cov_PropB,
  r$Time_Oracle, r$Time_Naive, r$Time_Plain, r$Time_Corr, r$Time_PropA, r$Time_PropB
 ))
}

cat(paste(c(
 "\\begin{table}[ht]",
 "\\centering",
 "\\caption{Simulation results for $\\theta_{11} = P_{\\text{true}}(X=1, Y=1)$ across swap rates $s$ and mismatch rates $\\alpha$ ($N = 5{,}000$, $1{,}000$ replications). Plain, Corr., and Prop.\\ denote Plain Adjustment EM, Adjustment EM with corrected mismatch rate, and Proposed Mixture EM, respectively, where (A) and (B) use asymptotic and bootstrap ($B = 200$) standard errors.}",
 "\\label{tab:sim_results}",
 "{\\footnotesize",
 "\\setlength{\\tabcolsep}{0pt}",
 "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}ccrrrrrrrrrr}",
 "\\toprule",
 "\\multicolumn{2}{c}{Design} & \\multicolumn{5}{c}{Bias} & \\multicolumn{5}{c}{RMSE} \\\\",
 "\\cmidrule(r){1-2} \\cmidrule(r){3-7} \\cmidrule{8-12}",
 "$s$ & $\\alpha$ & Oracle & Naive & Plain & Corr. & Prop. & Oracle & Naive & Plain & Corr. & Prop. \\\\",
 "\\midrule",
 rows_top,
 "\\bottomrule",
 "\\end{tabular*}",
 "\\par\\vspace{1em}",
 "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}ccrrrrrrrrrrrr}",
 "\\toprule",
 "\\multicolumn{2}{c}{Design} & \\multicolumn{6}{c}{Coverage Rate (95\\%)} & \\multicolumn{6}{c}{Average Run Time (Seconds)} \\\\",
 "\\cmidrule(r){1-2} \\cmidrule(r){3-8} \\cmidrule{9-14}",
 "$s$ & $\\alpha$ & Oracle & Naive & Plain & Corr. & \\begin{tabular}[b]{@{}r@{}}Prop.\\\\(A)\\end{tabular} & \\begin{tabular}[b]{@{}r@{}}Prop.\\\\(B)\\end{tabular} & Oracle & Naive & Plain & Corr. & \\begin{tabular}[b]{@{}r@{}}Prop.\\\\(A)\\end{tabular} & \\begin{tabular}[b]{@{}r@{}}Prop.\\\\(B)\\end{tabular} \\\\",
 "\\midrule",
 rows_bot,
 "\\bottomrule",
 "\\end{tabular*}",
 "}",
 "\\end{table}"
), collapse = "\n"), "\n")