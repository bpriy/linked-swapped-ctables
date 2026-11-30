library(readr)
library(dplyr)
library(ggplot2)

set.seed(1940)

# Load 1940 Massachusetts IPUMS extract
df <- read_fwf(
 "usa_00001.dat",
 fwf_cols(
  YEAR = c(1, 4),
  SAMPLE = c(5, 10),
  SERIAL = c(11, 18),
  HHWT = c(19, 28),
  NUMPERHH = c(29, 32),
  STATEICP = c(33, 34),
  STATEFIP = c(35, 36),
  COUNTYICP = c(37, 40),
  GQ = c(41, 41),
  OWNERSHP = c(42, 42),
  OWNERSHPD = c(43, 44)
 ),
 col_types = cols(.default = col_integer(), HHWT = col_double())
)

county_lookup <- data.frame(
 COUNTYICP = seq(10, 270, by = 20),
 County_ID = 1:14,
 County_Name = c(
  "Barnstable", "Berkshire", "Bristol", "Dukes", "Essex",
  "Franklin", "Hampden", "Hampshire", "Middlesex", "Nantucket",
  "Norfolk", "Plymouth", "Suffolk", "Worcester"
 )
)

hh <- df %>%
 distinct(SERIAL, .keep_all = TRUE) %>%
 filter(GQ %in% 1:2, OWNERSHP %in% 1:2) %>%
 inner_join(county_lookup, by = "COUNTYICP")

I_dim <- 14
J_dim <- 2
Z_id <- as.integer(factor(hh$NUMPERHH))
K_dim <- max(Z_id)
N <- nrow(hh)

# Largest household-size stratum with >= 2 distinct (County, Ownership) records
stratum_n <- table(hh$NUMPERHH)
non_const <- tapply(paste(hh$County_ID, hh$OWNERSHP), hh$NUMPERHH,
                    function(v) length(unique(v)) >= 2)
b_max <- max(stratum_n[non_const])

dp_eps <- function(s, b) {
 s_cut <- sqrt(b + 1) / (sqrt(b + 1) + 1)
 ifelse(s <= s_cut, log(b + 1) - log(s / (1 - s)), log(s / (1 - s)))
}

c(N = N, K = K_dim, b = b_max, eps_050 = dp_eps(0.50, b_max), 
  eps_001 = dp_eps(0.01, b_max))

tab3d <- function(x, y, z, I = I_dim, J = J_dim, K = K_dim) {
 array(tabulate(x + (y - 1) * I + (z - 1) * I * J, I * J * K), c(I, J, K))
}

# Permutation Swapping Algorithm (within-stratum)
psa_swap <- function(dat, s, idx_by_z) {
 if (s <= 0) return(dat)
 y_new <- dat$Y
 for (idx in idx_by_z) {
  nz <- length(idx)
  if (nz <= 1) next
  repeat {
   sel <- idx[rbinom(nz, 1, s) == 1]
   if (length(sel) != 1) break
  }
  if (length(sel) >= 2) {
   repeat {
    perm <- sample(sel)
    if (all(perm != sel)) break
   }
   y_new[sel] <- dat$Y[perm]
  }
 }
 dat$Y <- y_new
 dat
}

# Across-stratum mismatch error
add_mismatch <- function(dat, alpha) {
 if (alpha <= 0) return(dat)
 mis <- rbinom(nrow(dat), 1, alpha) == 1
 if (any(mis)) dat$Y[mis] <- sample(dat$Y, sum(mis), replace = TRUE)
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

# Em for mixture modeling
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
 
 for (m in seq_len(nrow(nz))) {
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

# test of independence -  Kronecker Jacobian + Moore-Penrose inverse
wald_indep <- function(theta, V) {
 I <- nrow(theta); J <- ncol(theta)
 tx <- rowSums(theta)
 ty <- colSums(theta)
 r <- as.vector(theta - outer(tx, ty))
 
 D_r <- diag(I * J) -
  kronecker(outer(ty, rep(1, J)), diag(I)) -
  kronecker(diag(J), outer(tx, rep(1, I)))
 
 V_r <- D_r %*% V %*% t(D_r)
 W <- drop(t(r) %*% MASS::ginv(V_r) %*% r)
 df <- (I - 1) * (J - 1)
 c(W = W, df = df, p_value = pchisq(W, df = df, lower.tail = FALSE))
}

table_metrics <- function(C_hat, C_true) {
 pe <- C_hat / sum(C_hat)
 pt <- C_true / sum(C_true)
 c(
  MAPE = mean(abs(C_hat - C_true) / C_true) * 100,
  KLD_1e3 = sum(pt * log(pt / pe)) * 1000,
  GOF = sum((C_hat - C_true)^2 / C_true)
 )
}

# 1 run - 14 x 2 table at s = 0.50, alpha = 0.10 
dat_true <- data.frame(Z = Z_id, X = hh$County_ID, Y = hh$OWNERSHP)
idx_by_z <- split(seq_len(N), dat_true$Z)

C_xyz_true <- tab3d(dat_true$X, dat_true$Y, dat_true$Z)
C_true <- apply(C_xyz_true, c(1, 2), sum)
se_orac <- N * asymp_vcov(C_xyz_true, 1, 0, 0)$se

s0 <- 0.50
a0 <- 0.10
g0 <- a0 + s0 - a0 * s0

dat_swap <- psa_swap(dat_true, s0, idx_by_z)
dat_obs <- add_mismatch(dat_swap, a0)

C_swap <- apply(tab3d(dat_swap$X, dat_swap$Y, dat_swap$Z), c(1, 2), sum)
C_xyz_obs <- tab3d(dat_obs$X, dat_obs$Y, dat_obs$Z)
plug <- get_plugins(C_xyz_obs)
C_obs <- plug$C

stopifnot(all(rowSums(C_swap) == rowSums(C_true)),
          all(colSums(C_swap) == colSums(C_true)))

fit_plain <- fit_mix_em(C_obs, 1 - a0, a0 * plug$P_ind)
fit_gamma <- fit_mix_em(C_obs, 1 - g0, g0 * plug$P_ind)
fit_prop <- fit_mix_em(C_obs, (1 - a0) * (1 - s0),
                       s0 * plug$P_ci + a0 * (1 - s0) * plug$P_ind)

C_plain <- N * fit_plain$theta

C_gamma <- N * fit_gamma$theta
C_prop <- N * fit_prop$theta

metrics_tab <- rbind(
 Oracle = table_metrics(C_true, C_true),
 Swapped = table_metrics(C_swap, C_true),
 Naive = table_metrics(C_obs, C_true),
 Plain_EM = table_metrics(C_plain, C_true),
 Gamma_EM = table_metrics(C_gamma, C_true),
 Proposed_EM = table_metrics(C_prop, C_true)
)
print(round(metrics_tab, 3))

# Standard errors and independence test
C_obs_2d <- array(C_obs, c(I_dim, J_dim, 1))
se_naive <- N * asymp_vcov(C_obs_2d, 1, 0, 0)$se
se_plain <- N * asymp_vcov(C_obs_2d, 1 - a0, 0, a0)$se
se_gamma <- N * asymp_vcov(C_obs_2d, 1 - g0, 0, g0)$se
vc_prop <- asymp_vcov(C_xyz_obs, (1 - a0) * (1 - s0), s0, a0 * (1 - s0))
print(wald_indep(fit_prop$theta, vc_prop$vcov))

se_tab <- data.frame(
 County = county_lookup$County_Name,
 SE_Oracle = round(se_orac[, 1], 1),
 SE_Naive = round(se_naive[, 1], 1),
 SE_Plain = round(se_plain[, 1], 1),
 SE_Gamma = round(se_gamma[, 1], 1),
 SE_Prop = round(N * vc_prop$se[, 1], 1),
 Ratio = round(N * vc_prop$se[, 1] / se_orac[, 1], 3)
)

print(se_tab)
summary(se_tab$Ratio)

# 20 reps across swap rates (alpha = 0.10)
s_vec <- c(0.01, 0.02, 0.03, 0.04, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50)
n_rep <- 20
est_levels <- c(
 "Naive (Unadjusted)",
 "Plain Adjustment EM",
 "Adjustment EM, Corrected Mismatch",
 "Proposed Mixture EM"
)

set.seed(1940)
out <- vector("list", length(s_vec) * n_rep)
k <- 0

for (sv in s_vec) {
 gv <- a0 + sv - a0 * sv
 w1 <- (1 - a0) * (1 - sv)
 for (r in 1:n_rep) {
  d_ob <- add_mismatch(psa_swap(dat_true, sv, idx_by_z), a0)
  pl <- get_plugins(tab3d(d_ob$X, d_ob$Y, d_ob$Z))
  
  C_pl <- N * fit_mix_em(pl$C, 1 - a0, a0 * pl$P_ind)$theta
  C_ga <- N * fit_mix_em(pl$C, 1 - gv, gv * pl$P_ind)$theta
  C_pr <- N * fit_mix_em(pl$C, w1, sv * pl$P_ci + a0 * (1 - sv) * pl$P_ind)$theta
  
  k <- k + 1
  out[[k]] <- data.frame(
   s = factor(sv, levels = s_vec),
   Estimator = factor(est_levels, levels = est_levels),
   MAPE = c(
    table_metrics(pl$C, C_true)["MAPE"],
    table_metrics(C_pl, C_true)["MAPE"],
    table_metrics(C_ga, C_true)["MAPE"],
    table_metrics(C_pr, C_true)["MAPE"]
   )
  )
 }
}

df_mape <- bind_rows(out)

cols <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7")
names(cols) <- est_levels

p_main <- ggplot(df_mape, aes(s, MAPE, color = Estimator, fill = Estimator)) +
 geom_hline(yintercept = 0, linetype = "dashed", color = "grey65", linewidth = 0.4) +
 geom_boxplot(alpha = 0.3, linewidth = 0.55, width = 0.62,
              outlier.size = 1, outlier.alpha = 0.75,
              position = position_dodge(0.72)) +
 scale_color_manual(values = cols) +
 scale_fill_manual(values = cols) +
 scale_y_continuous(breaks = seq(0, 16, 4)) +
 labs(x = expression("Swap rate (" * italic(s) * ")"),
      y = "Mean absolute percentage error (%)") +
 theme_bw(base_size = 12) +
 theme(
  panel.grid = element_blank(),
  legend.position = "inside",
  legend.position.inside = c(0.025, 0.965),
  legend.justification = c(0, 1),
  legend.title = element_blank(),
  legend.background = element_rect(fill = "white", color = "grey40", linewidth = 0.35)
 )

ggsave("Figure_MA_14x2_MAPE.pdf", p_main, width = 8, height = 4.6)

# LaTeX Table 3
fmt_int <- function(x) formatC(round(x), format = "f", digits = 0, big.mark = ",")

mat_tab3 <- cbind(
 rowSums(C_true), C_true, C_swap, C_obs, C_plain, C_gamma, C_prop
)
tot_tab3 <- colSums(mat_tab3)

rows_tab3 <- sapply(1:I_dim, function(i) {
 paste(c(county_lookup$County_Name[i], fmt_int(mat_tab3[i, ])), collapse = " & ")
})
rows_tab3 <- paste0(rows_tab3, " \\\\")

tot_row <- paste0(
 "\\textbf{Total} & ", paste(fmt_int(tot_tab3), collapse = " & "), " \\\\"
)

mc2 <- function(vals) paste(sprintf("\\multicolumn{2}{c}{%s}", vals), collapse = " & ")

cat(paste(c(
 "\\begin{table}[htpb]",
 "\\centering",
 "\\caption{Comparison of two-way tabulations of dwelling ownership by county for the 1940 Massachusetts Census ($N = 1{,}128{,}692$) under one realization of PSA at $s = 0.50$ ($\\epsilon_{\\mathcal{D}} = 12.48$, $b = 264{,}331$) and across-stratum mismatch error at $\\alpha = 0.10$. Estimated county counts are rounded to the nearest integer, and totals reflect unrounded estimates.}",
 "\\label{tab:ma_14x2}",
 "\\resizebox{\\textwidth}{!}{",
 "\\begin{tabular}{lrrrrrrrrrrrrr}",
 "\\toprule",
 " & & \\multicolumn{2}{c}{\\textbf{Oracle}} & \\multicolumn{2}{c}{\\textbf{Swapped Only}} & \\multicolumn{2}{c}{\\textbf{Naive}} & \\multicolumn{2}{c}{\\textbf{Plain Adj.\\ EM}} & \\multicolumn{2}{c}{\\textbf{Corr.\\ Mismatch EM}} & \\multicolumn{2}{c}{\\textbf{Proposed Mixture EM}} \\\\",
 " & & \\multicolumn{2}{c}{(1940 Full Count)} & \\multicolumn{2}{c}{($s=0.50, \\alpha=0$)} & \\multicolumn{2}{c}{($s=0.50, \\alpha=0.10$)} & \\multicolumn{2}{c}{($\\alpha=0.10$)} & \\multicolumn{2}{c}{($\\gamma=0.55$)} & \\multicolumn{2}{c}{($s=0.50, \\alpha=0.10$)} \\\\",
 "\\cmidrule(lr){3-4} \\cmidrule(lr){5-6} \\cmidrule(lr){7-8} \\cmidrule(lr){9-10} \\cmidrule(lr){11-12} \\cmidrule(lr){13-14}",
 "\\textbf{County} & \\textbf{Total} & \\textbf{Owned} & \\textbf{Rented} & \\textbf{Owned} & \\textbf{Rented} & \\textbf{Owned} & \\textbf{Rented} & \\textbf{Owned} & \\textbf{Rented} & \\textbf{Owned} & \\textbf{Rented} & \\textbf{Owned} & \\textbf{Rented} \\\\",
 "\\midrule",
 rows_tab3,
 "\\midrule",
 tot_row,
 "\\midrule",
 paste0("\\multicolumn{2}{l}{\\textbf{MAPE (\\%)}} & ", mc2(sprintf("%.2f\\%%", metrics_tab[, "MAPE"])), " \\\\"),
 paste0("\\multicolumn{2}{l}{\\textbf{KLD ($\\times 10^3$)}} & ", mc2(sprintf("%.3f", metrics_tab[, "KLD_1e3"])), " \\\\"),
 paste0("\\multicolumn{2}{l}{\\textbf{GOF}} & ", mc2(formatC(metrics_tab[, "GOF"], format = "f", digits = 1, big.mark = ",")), " \\\\"),
 "\\bottomrule",
 "\\end{tabular}",
 "}",
 "\\end{table}"
), collapse = "\n"), "\n")