set.seed(2025)

N <- 100000
s <- 0.30
alpha <- 0.20

# Simulate (X, Y) within strata Z in {1, 2}
grid <- expand.grid(X = 0:1, Y = 0:1) # (0,0), (1,0), (0,1), (1,1)
p_z1 <- c(0.2, 0.1, 0.1, 0.6)
p_z2 <- c(0.6, 0.1, 0.1, 0.2)

Z <- sample(1:2, N, replace = TRUE)
cell <- integer(N)
cell[Z == 1] <- sample(1:4, sum(Z == 1), replace = TRUE, prob = p_z1)
cell[Z == 2] <- sample(1:4, sum(Z == 2), replace = TRUE, prob = p_z2)
X <- grid$X[cell]
Y <- grid$Y[cell]

P_oracle <- prop.table(table(X, Y))

# step 1. within-stratum swapping (independent draws from conditional margin)
Y_tilde <- Y
for (z in 1:2) {
 idx <- which(Z == z)
 sw <- idx[rbinom(length(idx), 1, s) == 1]
 Y_tilde[sw] <- sample(Y[idx], length(sw), replace = TRUE)
}

# step 2. across-stratum mismatch error
Y_star <- Y_tilde
mis <- rbinom(N, 1, alpha) == 1
Y_star[mis] <- sample(Y_tilde, sum(mis), replace = TRUE)

C <- table(X, Y_star)
P_naive <- prop.table(C)

# plug-in marginal independence and conditional independence
P_ind <- outer(prop.table(table(X)), prop.table(table(Y_star)))
P_ci_tilde <- matrix(0, 2, 2)
for (z in 1:2) {
 pz <- mean(Z == z)
 P_ci_tilde <- P_ci_tilde +
  pz * outer(prop.table(table(X[Z == z])), prop.table(table(Y_star[Z == z])))
}

# EM - sum(C * log(w1 * theta + bg))
fit_mix_em <- function(C, w1, bg, tol = 1e-8, maxit = 1000) {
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
 list(theta = theta, iters = it, loglik = ll_new)
}

gamma <- alpha + s - alpha * s
w1 <- (1 - alpha) * (1 - s)

est_plain <- fit_mix_em(C, 1 - alpha, alpha * P_ind)
est_gamma <- fit_mix_em(C, 1 - gamma, gamma * P_ind)
est_prop <- fit_mix_em(C, w1, s * P_ci_tilde + alpha * (1 - s) * P_ind)

# tab 2
vec_row <- function(M) c(p00 = M[1, 1], p01 = M[1, 2], p10 = M[2, 1], p11 = M[2, 2])
res <- rbind(
 Oracle = vec_row(P_oracle),
 Naive = vec_row(P_naive),
 Plain_EM = vec_row(est_plain$theta),
 Gamma_EM = vec_row(est_gamma$theta),
 Proposed_EM = vec_row(est_prop$theta)
)
print(round(res, 3))