# =====================================================================
# Bayesian Hierarchical Procrustes (tangent space) — Conjugate Gibbs
# Robust to sparse sites. Progress bars. Colorful plots + paper tables.
# =====================================================================

set.seed(42)

# ---- Packages ----
req <- c(
  "data.table","dplyr","tidyr","tibble","readr","stringr","purrr",
  "ggplot2","viridis","ggrepel","patchwork","ggridges",
  "Matrix","mvtnorm","posterior","janitor","glue",
  "GGally","pROC","matrixStats","progress","pbapply"
)
miss <- setdiff(req, rownames(installed.packages()))
if (length(miss)) install.packages(miss, quiet = TRUE)
invisible(lapply(req, library, character.only = TRUE))

# ---- Output folders ----
stamp  <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUTDIR <- file.path(getwd(), paste0("bhpm_out_", stamp))
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTDIR, "figures"), showWarnings = FALSE)
dir.create(file.path(OUTDIR, "tables"),  showWarnings = FALSE)
message("All outputs will be written to: ", OUTDIR)

# ---- Palettes ----
scale_col  <- scale_color_viridis(discrete = TRUE, end = 0.95)
scale_fill <- scale_fill_viridis(discrete = TRUE, end = 0.95)

# ------------------------- 1) Configuration ---------------------------
USE_SIMULATED <- TRUE   # <<< SET TO FALSE to use your real data

# Species names and counts (match paper)
sp_names <- c("C. oxystoma","C. peregrinus","C. innoxius")
n_by_g   <- c(139L, 148L, 110L)
G        <- length(n_by_g)

# Landmarks and tangent-space dimension
p_landmarks <- 11L
q           <- 2*p_landmarks - 4L  # 18 DOF

# Sites (simulation only; real data will overwrite)
S_sites <- 8L

# ------------------- 2) Helpers ---------------------
softmax <- function(x) { ex <- exp(x - max(x)); ex / sum(ex) }

logdens_iso <- function(y, mean, sig2) {
  q <- length(y)
  r <- y - mean
  -0.5*q*log(2*pi*sig2) - 0.5 * sum(r*r) / sig2
}

hellinger_gauss_iso <- function(mu1, sig1, mu2, sig2) {
  q  <- length(mu1)
  dm <- sum((mu1 - mu2)^2)
  sbar <- 0.5*(sig1 + sig2)
  term <- 0.25 * dm / sbar + 0.5*q*log(sbar) - 0.25*q*(log(sig1) + log(sig2))
  1 - exp(-term)
}

approx_tv_gauss_iso <- function(mu1, sig1, mu2, sig2, M = 4000) {
  y  <- mvtnorm::rmvnorm(M, mean = mu1, sigma = diag(sig1, nrow=length(mu1)))
  f1 <- mvtnorm::dmvnorm(y, mean = mu1, sigma = diag(sig1, length(mu1)))
  f2 <- mvtnorm::dmvnorm(y, mean = mu2, sigma = diag(sig2, length(mu2)))
  0.5 * mean(abs(f1 - f2))
}

# ---------------------- 3) Data ---------------------------
# ========== REAL DATA (choose one) ==========
# <<< REAL DATA (A): Raw landmarks (p x 2 x n) -> GPA -> tangent y
# library(geomorph)
# land <- readRDS("PATH/your_landmarks_array.rds")
# if (length(dim(land)) == 3 && dim(land)[1] != p_landmarks) land <- aperm(land, c(2,3,1))
# n <- dim(land)[3]
# meta <- readr::read_csv("PATH/your_metadata.csv")  # columns: species, site, ...
# stopifnot(nrow(meta) == n)
# gp <- geomorph::gpagen(land, PrinAxes = TRUE)
# CS <- gp$Csize
# X  <- matrix(aperm(gp$coords, c(3,1,2)), nrow = n)  # n x (p*2)
# pc <- prcomp(scale(X, center=TRUE, scale=FALSE), center=FALSE)
# y  <- pc$x[, 1:q, drop=FALSE]
# ell <- log(CS)
# sp <- factor(meta$species, levels = sp_names)
# s  <- factor(meta$site)

# <<< REAL DATA (B): Already tangent (n x q) + ell + species + site
# df  <- readr::read_csv("PATH/your_tangent_data.csv") # species, site, ell, y1..y18
# y   <- as.matrix(dplyr::select(df, dplyr::starts_with("y")))
# ell <- df$ell
# sp  <- factor(df$species, levels = sp_names)
# s   <- factor(df$site)
# n   <- nrow(y)

# ========== SIMULATED (default) ==========
if (USE_SIMULATED) {
  n  <- sum(n_by_g)
  g  <- rep(1:G, times = n_by_g)
  s  <- sample(1:S_sites, size = n, replace = TRUE, prob = softmax(seq_len(S_sites)))
  sp <- factor(g, labels = sp_names)
  s  <- factor(s, levels = 1:S_sites, labels = paste0("Site_", seq_len(S_sites)))
  
  # Centroid size
  ell_means <- c(3.70, 3.60, 3.65)
  ell_sds   <- c(0.10, 0.12, 0.11)
  ell <- rnorm(n, mean = ell_means[g], sd = ell_sds[g])
  ellc <- ell - mean(ell)
  
  # True params
  mu_true <- rbind(
    c(rep( 0.10, 6), rep(0, q-6)),
    c(rep(-0.10, 6), rep(0, q-6)),
    c(rep( 0.00, 6), rep(0, q-6))
  )
  B_true  <- rbind(
    c(rep( 0.05, 4), rep(0, q-4)),
    c(rep(-0.02, 4), rep(0, q-4)),
    c(rep( 0.03, 4), rep(0, q-4))
  )
  sig2_true <- c(0.022, 0.028, 0.025)
  tau2_true <- 0.06^2
  
  # Site effects
  Slev <- levels(s); S <- length(Slev)
  u_site_true <- matrix(rnorm(S*q, 0, sqrt(tau2_true)), nrow = S, ncol = q)
  
  # Generate y
  y <- matrix(NA_real_, n, q)
  for (i in seq_len(n)) {
    gi <- g[i]; si <- match(s[i], Slev)
    mean_i <- mu_true[gi,] + B_true[gi,]*ellc[i] + u_site_true[si,]
    y[i,]  <- mvtnorm::rmvnorm(1, mean = mean_i, sigma = diag(sig2_true[gi], q))
  }
}

# ------------------ 4) Train/Test split by Site -----------------------
set.seed(123)
site_levels <- levels(s)
S <- length(site_levels)
S_train <- max(1, ceiling(0.7 * S))
sites_train <- sample(site_levels, S_train)
sites_test  <- setdiff(site_levels, sites_train)

idx_train <- which(s %in% sites_train)
idx_test  <- which(s %in% sites_test)

dat_all <- tibble(id = 1:n, species = sp, site = s, ell = ell)
ellc_all <- ell - mean(ell[idx_train])  # center by TRAIN mean

# TRAIN matrices
X_train <- cbind(1, ellc_all[idx_train])      # intercept + ellc
y_train <- y[idx_train,, drop=FALSE]
g_train <- as.integer(droplevels(sp[idx_train]))      # 1..G
s_train <- as.integer(factor(s[idx_train], levels = sites_train))
n_tr    <- length(idx_train)
S_tr    <- length(sites_train)

# ----------------- 5) Conjugate model + Gibbs -------------------------
# y_i | g_i, s_i ~ N_q( mu_g + beta_g * ellc_i + u_{s_i},  sig2_g I_q )
# Priors: mu_g ~ N(0, c0^2 I), beta_g ~ N(0, b0^2 I), sig2_g ~ IG(a0,b0),
#         u_s ~ N(0, tau2 I),  tau2 ~ IG(au0, bu0)

# Hyper-parameters (weakly-informative, stable)
c0  <- 1.0
b0  <- 0.5
a0  <- 2.5; b0_sig <- 0.05
au0 <- 2.5; bu0    <- 0.05

# MCMC settings
n_iter  <- 5000
burn    <- 2000
thin    <- 3
keep    <- seq(burn+1, n_iter, by=thin)
n_keep  <- length(keep)

# Storage
mu_draws    <- array(NA_real_, dim = c(n_keep, G, q))
beta_draws  <- array(NA_real_, dim = c(n_keep, G, q))
sig2_draws  <- matrix(NA_real_, nrow = n_keep, ncol = G)
tau2_draws  <- numeric(n_keep)
u_draws     <- array(NA_real_, dim = c(n_keep, S_tr, q))
loglik_tr   <- matrix(NA_real_, nrow = n_keep, ncol = n_tr)

# Init
mu_g    <- matrix(0, nrow=G, ncol=q)
beta_g  <- matrix(0, nrow=G, ncol=q)
sig2_g  <- rep(0.03, G)
tau2    <- 0.01
u_s     <- matrix(0, nrow=S_tr, ncol=q)

# Indices by species and by site (SAFE)
idx_by_g <- lapply(1:G, function(gk) which(g_train == gk))
idx_by_s <- lapply(1:S_tr, function(si) which(s_train == si))

# Progress bar
pb <- progress::progress_bar$new(
  format = "Gibbs [:bar] :percent  ETA: :eta  it=:current",
  total = n_iter, clear = FALSE, width = 70
)

for (it in seq_len(n_iter)) {
  pb$tick()
  
  # --- (mu_g, beta_g) updates ---
  V0inv <- diag(c(1/c0^2, 1/b0^2))
  for (gk in 1:G) {
    I_g <- idx_by_g[[gk]]
    if (length(I_g) == 0) next
    Xg  <- X_train[I_g,,drop=FALSE]
    XtX <- crossprod(Xg)
    Sg2 <- sig2_g[gk]
    Vn  <- solve(V0inv + XtX / Sg2)   # same for every dimension
    for (d in 1:q) {
      ygd    <- y_train[I_g, d]
      off    <- u_s[s_train[I_g], d]
      yg_off <- ygd - off
      Xty    <- crossprod(Xg, yg_off)
      mn     <- Vn %*% (Xty / Sg2)
      bd     <- as.numeric(mvtnorm::rmvnorm(1, mean = mn, sigma = Vn))
      mu_g[gk,d]   <- bd[1]
      beta_g[gk,d] <- bd[2]
    }
  }
  
  # --- u_s updates (per site, per dim) ---
  for (s0 in 1:S_tr) {
    I_s <- idx_by_s[[s0]]
    if (length(I_s) == 0) next
    inv_sig_vec <- 1/sig2_g[g_train[I_s]]
    sum_inv     <- sum(inv_sig_vec)
    V_us        <- 1/(1/tau2 + sum_inv)  # scalar variance for each dim
    for (d in 1:q) {
      resid_s <- y_train[I_s, d] - mu_g[g_train[I_s], d] - beta_g[g_train[I_s], d]*X_train[I_s,2]
      m_us    <- V_us * sum(resid_s * inv_sig_vec)
      u_s[s0,d] <- rnorm(1, mean = m_us, sd = sqrt(V_us))
    }
  }
  
  # --- sig2_g updates (IG) ---
  for (gk in 1:G) {
    I_g <- idx_by_g[[gk]]
    if (length(I_g) == 0) next
    resid <- y_train[I_g,,drop=FALSE] -
      (mu_g[rep(gk, length(I_g)),,drop=FALSE] +
         beta_g[rep(gk, length(I_g)),,drop=FALSE]*X_train[I_g,2]) -
      u_s[s_train[I_g],,drop=FALSE]
    SSR <- sum(resid^2)
    a_n <- a0 + 0.5 * length(I_g) * q
    b_n <- b0_sig + 0.5 * SSR
    sig2_g[gk] <- 1 / rgamma(1, shape = a_n, rate = b_n)
  }
  
  # --- tau2 update (IG) ---
  SSU <- sum(u_s^2)
  a_t <- au0 + 0.5 * S_tr * q
  b_t <- bu0 + 0.5 * SSU
  tau2 <- 1 / rgamma(1, shape = a_t, rate = b_t)
  
  # --- store draws + train log-lik ---
  if (it %in% keep) {
    k <- which(keep == it)
    mu_draws[k,,]   <- mu_g
    beta_draws[k,,] <- beta_g
    sig2_draws[k,]  <- sig2_g
    tau2_draws[k]   <- tau2
    u_draws[k,,]    <- u_s
    for (j in 1:n_tr) {
      gj <- g_train[j]; sj <- s_train[j]
      mean_j <- mu_g[gj,] + beta_g[gj,]*X_train[j,2] + u_s[sj,]
      loglik_tr[k,j] <- logdens_iso(y_train[j,], mean_j, sig2_g[gj])
    }
  }
}

# ---- Save draws ----
saveRDS(list(mu=mu_draws, beta=beta_draws, sig2=sig2_draws,
             tau2=tau2_draws, u=u_draws, loglik=loglik_tr),
        file.path(OUTDIR, "tables", "mcmc_draws.rds"))

# -------------------- 6) Summaries + EDA ----------------------
mu_hat    <- apply(mu_draws,    c(2,3), mean)   # G x q
beta_hat  <- apply(beta_draws,  c(2,3), mean)   # G x q
sig2_hat  <- colMeans(sig2_draws)               # length G
tau2_hat  <- mean(tau2_draws)

post_key <- tibble(
  Species = sp_names,
  Sigma2  = sig2_hat,
  Beta_L2 = apply(beta_hat, 1, function(v) sqrt(sum(v^2))),
  Mu_L2   = apply(mu_hat, 1, function(v) sqrt(sum(v^2)))
)
readr::write_csv(post_key, file.path(OUTDIR, "tables", "posterior_key_params.csv"))

# PCA viz
pc <- prcomp(y, center = TRUE, scale. = FALSE)
pca_df <- dat_all %>% mutate(PC1 = pc$x[,1], PC2 = pc$x[,2])

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = species, shape = site)) +
  geom_point(alpha = 0.85, size = 2) + scale_col + theme_minimal(base_size = 12) +
  labs(title = "Tangent-space PCA (all data)", subtitle = "Colored by species; shaped by site")
ggsave(file.path(OUTDIR, "figures", "pca_scatter_all.png"), p_pca, width = 7.2, height = 5.4, dpi = 300)

# Ridge plot for ell
p_ridge <- ggplot(dat_all, aes(x = ell, y = species, fill = species)) +
  ggridges::geom_density_ridges(alpha = 0.85, color="white") +
  scale_fill + theme_minimal(base_size = 12) +
  labs(x = "log(Centroid Size)", y = NULL, title = "Allometry signal by species")
ggsave(file.path(OUTDIR, "figures", "ridge_ell_by_species.png"), p_ridge, width = 7, height = 5, dpi = 300)

# ---------------- 7) Posterior Predictive Checks (TRAIN) --------------
set.seed(99)
D_take <- min(800, n_keep)
idxD   <- sample(seq_len(n_keep), D_take)

T_obs <- rep(NA_real_, n_tr)
T_rep <- matrix(NA_real_, n_tr, D_take)

pb2 <- progress::progress_bar$new(
  format = "PPP [:bar] :percent  ETA: :eta  draw=:current",
  total = D_take, clear = FALSE, width = 70
)

for (dd in seq_along(idxD)) {
  pb2$tick()
  k <- idxD[dd]
  mu_k    <- mu_draws[k,,]
  beta_k  <- beta_draws[k,,]
  sig2_k  <- sig2_draws[k,]
  u_k     <- u_draws[k,,]
  for (j in 1:n_tr) {
    gj <- g_train[j]; sj <- s_train[j]
    mean_j <- mu_k[gj,] + beta_k[gj,]*X_train[j,2] + u_k[sj,]
    if (dd == 1) {
      r <- y_train[j,] - mean_j
      T_obs[j] <- sum(r*r) / sig2_k[gj]
    }
    yrep <- mean_j + rnorm(q, 0, sqrt(sig2_k[gj]))
    rr   <- yrep - mean_j
    T_rep[j,dd] <- sum(rr*rr) / sig2_k[gj]
  }
}

ppp_vals <- rowMeans(T_rep >= T_obs)
ppp_vals[!is.finite(ppp_vals)] <- NA_real_

ppc_tbl <- tibble(
  id    = idx_train,
  species = sp[idx_train],
  site    = s[idx_train],
  T_obs   = T_obs,
  ppp     = ppp_vals
) %>% arrange(ppp)

readr::write_csv(ppc_tbl, file.path(OUTDIR, "tables", "ppc_train.csv"))

p_ppp <- ggplot(ppc_tbl %>% filter(is.finite(ppp)), aes(x = ppp, fill = species)) +
  geom_histogram(position = "identity", bins = 30, alpha = 0.85) +
  scale_fill + theme_minimal(base_size = 12) +
  labs(title = "Posterior Predictive p-values (TRAIN)", x = "PPP p-value", y = "Count")
ggsave(file.path(OUTDIR, "figures", "ppp_hist_train.png"), p_ppp, width = 7, height = 5, dpi = 300)

readr::write_csv(ppc_tbl %>% slice_head(n = 20), file.path(OUTDIR, "tables", "ppc_top20.csv"))

# --------------- 8) Predictive classification (TEST) ------------------
X_test   <- cbind(1, ellc_all[idx_test])
y_test   <- y[idx_test,, drop=FALSE]
sp_test  <- sp[idx_test]
site_test<- s[idx_test]
n_te     <- length(idx_test)

post_test <- matrix(NA_real_, nrow = n_te, ncol = G)
colnames(post_test) <- sp_names

pb3 <- progress::progress_bar$new(
  format = "Predict [:bar] :percent  ETA: :eta  obs=:current",
  total = max(1, n_te), clear = FALSE, width = 70
)

if (n_te > 0) {
  for (i in 1:n_te) {
    pb3$tick()
    site_i <- as.character(site_test[i])
    seen   <- site_i %in% sites_train
    ll_g <- rep(NA_real_, G)
    for (gk in 1:G) {
      lps <- numeric(D_take)
      for (ddd in seq_along(idxD)) {
        k <- idxD[ddd]
        mu_k    <- mu_draws[k,,]
        beta_k  <- beta_draws[k,,]
        sig2_k  <- sig2_draws[k,]
        tau2_k  <- tau2_draws[k]
        if (seen) {
          si <- match(site_i, sites_train)
          u_k <- u_draws[k,,]
          mean_i <- mu_k[gk,] + beta_k[gk,]*X_test[i,2] + u_k[si,]
          lps[ddd] <- logdens_iso(y_test[i,], mean_i, sig2_k[gk])
        } else {
          mean_i <- mu_k[gk,] + beta_k[gk,]*X_test[i,2]
          lps[ddd] <- logdens_iso(y_test[i,], mean_i, sig2_k[gk] + tau2_k)
        }
      }
      ll_g[gk] <- matrixStats::logSumExp(lps) - log(D_take)
    }
    if (all(is.finite(ll_g))) {
      post_test[i,] <- softmax(ll_g + log(rep(1/G, G)))
    } else {
      post_test[i,] <- NA_real_
    }
  }
}

# Save posteriors for TEST rows
if (n_te > 0) {
  post_test_df <- as_tibble(post_test)
  names(post_test_df) <- sp_names
  post_test_df <- bind_cols(
    tibble(id = idx_test, site = site_test, species_true = sp_test),
    post_test_df,
    tibble(pmax = apply(post_test, 1, function(r) if (all(is.finite(r))) max(r) else NA_real_))
  )
  readr::write_csv(post_test_df, file.path(OUTDIR, "tables", "posteriors_test.csv"))
}

# Reject-option calibration (handle NA rows safely)
valid_row <- if (n_te > 0) apply(post_test, 1, function(x) all(is.finite(x))) else logical(0)
pred_class <- rep(NA_character_, n_te)
if (n_te > 0 && any(valid_row)) {
  pred_class[valid_row] <- sp_names[max.col(post_test[valid_row, , drop=FALSE], ties.method = "first")]
}
pred_class <- factor(pred_class, levels = sp_names)

pmax <- if (n_te > 0) apply(post_test, 1, function(r) if (all(is.finite(r))) max(r) else NA_real_) else numeric(0)

grid_t <- seq(0.5, 0.99, by = 0.01)
acc_fun <- function(t) {
  keep <- !is.na(pmax) & (pmax >= t)
  if (!any(keep)) return(c(acc = NA_real_, rej = 1))
  acc <- mean(sp_test[keep] == pred_class[keep], na.rm = TRUE)
  rej <- mean(!keep)
  c(acc = acc, rej = rej)
}
if (n_te > 0) {
  acc_mat <- sapply(grid_t, acc_fun)
  acc_df  <- tibble(t = grid_t, acc = acc_mat["acc",], rej = acc_mat["rej",])
  t_star  <- acc_df %>% filter(rej <= 0.20) %>% arrange(desc(acc)) %>% slice(1) %>% pull(t)
  if (!length(t_star) || is.na(t_star)) t_star <- 0.8
  
  pred_final <- ifelse(!is.na(pmax) & (pmax >= t_star), as.character(pred_class), "Reject")
  pred_final <- factor(pred_final, levels = c(sp_names, "Reject"))
  
  # Confusion (with Reject)
  cm <- table(True = sp_test, Pred = pred_final)
  cm_df <- as.data.frame(cm)
  readr::write_csv(cm_df, file.path(OUTDIR, "tables", "confusion_with_reject.csv"))
  
  p_cm <- ggplot(cm_df, aes(Pred, True, fill = Freq)) +
    geom_tile(color = "white") + geom_text(aes(label = Freq), color = "white", size = 4) +
    scale_fill_viridis_c(end = 0.95) + theme_minimal(base_size = 12) +
    labs(title = glue::glue("Confusion Matrix (TEST) with Reject, t*={round(t_star,2)}"),
         x = "Predicted", y = "True")
  ggsave(file.path(OUTDIR, "figures", "confusion_with_reject.png"), p_cm, width = 7, height = 5, dpi = 300)
  
  # Calibration plot
  cal_df <- tibble(pmax = pmax, species_true = sp_test, pred = pred_class) %>%
    mutate(bin = cut(pmax, breaks = seq(0.5, 1, by = 0.05), include.lowest = TRUE)) %>%
    filter(!is.na(bin)) %>%
    group_by(bin) %>%
    summarise(avg_p = mean(pmax), acc = mean(species_true == pred, na.rm = TRUE), n = n(), .groups="drop")
  p_cal <- ggplot(cal_df, aes(avg_p, acc)) +
    geom_point(aes(size = n), alpha = 0.9) +
    geom_abline(slope = 1, intercept = 0, linetype = 2) +
    theme_minimal(base_size = 12) +
    labs(title = "Calibration of Max Posterior (TEST)",
         x = "Avg. predicted prob. (bin)", y = "Empirical accuracy")
  ggsave(file.path(OUTDIR, "figures", "calibration_test.png"), p_cal, width = 6.5, height = 5, dpi = 300)
  
  # Metrics
  keep_mask <- (!is.na(pmax)) & (pred_final != "Reject")
  metrics <- tibble(
    Accuracy       = mean(sp_test[keep_mask] == pred_class[keep_mask], na.rm = TRUE),
    RejectionRate  = mean(!keep_mask)
  )
  readr::write_csv(metrics, file.path(OUTDIR, "tables", "test_metrics.csv"))
}

# --------------- 9) Inter-species divergence (posterior mean) ---------
div_pairs <- t(combn(1:G, 2))
div_tbl <- purrr::map_dfr(seq_len(nrow(div_pairs)), function(i) {
  g1 <- div_pairs[i,1]; g2 <- div_pairs[i,2]
  mu1 <- mu_hat[g1,]; mu2 <- mu_hat[g2,]
  s1  <- sig2_hat[g1]; s2 <- sig2_hat[g2]
  H2  <- hellinger_gauss_iso(mu1, s1, mu2, s2)
  TV  <- approx_tv_gauss_iso(mu1, s1, mu2, s2, M = 4000)
  tibble(pair = paste(sp_names[g1], "vs", sp_names[g2]),
         Hellinger2 = H2, TV_approx = TV)
})
readr::write_csv(div_tbl, file.path(OUTDIR, "tables", "divergences.csv"))

p_div <- div_tbl %>%
  tidyr::pivot_longer(c(Hellinger2, TV_approx), names_to = "metric", values_to = "value") %>%
  ggplot(aes(x = pair, y = value, fill = metric)) +
  geom_col(position = position_dodge(width=0.7)) +
  scale_fill_viridis(discrete = TRUE, end = 0.95) +
  theme_minimal(base_size = 12) + coord_flip() +
  labs(title = "Inter-species divergence (posterior mean, isotropic Σ_g)",
       x = NULL, y = "Distance")
ggsave(file.path(OUTDIR, "figures", "divergences.png"), p_div, width = 7, height = 5, dpi = 300)

# ----------- 10) Extra figures + counts -------------------------------
means_on_pc <- tibble(
  species = sp_names,
  m1 = as.numeric(mu_hat %*% pc$rotation[,1]),
  m2 = as.numeric(mu_hat %*% pc$rotation[,2])
)
p_means <- ggplot(pca_df, aes(PC1, PC2, color = species)) +
  geom_point(alpha = 0.28, size = 1.5) +
  geom_point(data = means_on_pc, aes(x = m1, y = m2, color = species),
             size = 4, shape = 18) +
  scale_col + theme_minimal(base_size = 12) +
  labs(title = "Species mean shapes projected to PCA(y)")
ggsave(file.path(OUTDIR, "figures", "species_means_on_pca.png"), p_means, width = 7, height = 5, dpi = 300)

ct_all <- dat_all %>%
  mutate(split = ifelse(id %in% idx_train, "TRAIN", "TEST")) %>%
  dplyr::count(split, species, site, name = "n") %>%           # << fix: force dplyr::count
  arrange(split, species, desc(n))
readr::write_csv(ct_all, file.path(OUTDIR, "tables", "counts_by_split_species_site.csv"))

# ---- Session info ----
writeLines(capture.output(sessionInfo()), con = file.path(OUTDIR, "tables", "sessionInfo.txt"))
message("DONE. See outputs in: ", OUTDIR)

# =====================================================================
# REAL DATA NOTES:
# - Use the REAL DATA block (A) or (B). Keep q=18 dims.
# - Ensure species factor levels == sp_names (order matters).
# - Increase n_iter (e.g., 15000) for the paper; inspect convergence.
# - Unseen TEST sites are integrated via adding tau2 to sig2_g (reject-option ready).
# =====================================================================


# =========================
# ADD-ON: Recovery plots/tables for simulation
# (Paste AFTER your existing code; it reuses objects from above)
# =========================

# ---- 0) Helpers ----
qfun <- function(x, p = c(.025,.5,.975)) stats::quantile(x, probs = p, na.rm = TRUE)
num  <- function(x, k=3) format(round(x, k), nsmall=k, trim = TRUE)

# ---- 1) Truth vs estimated: sigma^2_g, ||B||, ||mu|| ----
if (exists("USE_SIMULATED") && isTRUE(USE_SIMULATED)) {
  # True L2 norms
  Beta_L2_true <- apply(B_true, 1, function(v) sqrt(sum(v^2)))
  Mu_L2_true   <- apply(mu_true, 1, function(v) sqrt(sum(v^2)))
  
  beta_L2_hat <- apply(beta_hat, 1, function(v) sqrt(sum(v^2)))
  mu_L2_hat   <- apply(mu_hat, 1, function(v) sqrt(sum(v^2)))
  
  truth_est <- tibble::tibble(
    Species         = sp_names,
    sigma2_true     = sig2_true,
    sigma2_hat      = sig2_hat,
    sigma2_abs_err  = sigma2_hat - sig2_true,
    sigma2_rel_pct  = 100*(sig2_hat/sig2_true - 1),  # renamed to avoid '%'
    beta_L2_true    = Beta_L2_true,
    beta_L2_hat     = beta_L2_hat,
    beta_L2_abs_err = beta_L2_hat - Beta_L2_true,
    mu_L2_true      = Mu_L2_true,
    mu_L2_hat       = mu_L2_hat,
    mu_L2_abs_err   = mu_L2_hat - Mu_L2_true
  )
  readr::write_csv(truth_est, file.path(OUTDIR, "tables", "truth_vs_estimates_summary.csv"))
  
  # Bar comparisons for norms
  df_norms <- tidyr::pivot_longer(
    truth_est,
    cols = c(beta_L2_true, beta_L2_hat, mu_L2_true, mu_L2_hat),
    names_to = "which", values_to = "value"
  ) %>%
    dplyr::mutate(
      kind       = ifelse(grepl("^beta", which), "||B||_2", "||mu||_2"),
      truth_est  = ifelse(grepl("_true$", which), "Truth", "Posterior mean")
    )
  
  p_norms <- ggplot2::ggplot(df_norms, aes(x = Species, y = value, fill = truth_est)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.7)) +
    ggplot2::facet_wrap(~ kind, scales = "free_y") +
    viridis::scale_fill_viridis(discrete = TRUE, end = 0.95) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::labs(title = "Truth vs posterior norms (by species)",
                  y = "L2 norm", x = NULL, fill = NULL)
  ggplot2::ggsave(file.path(OUTDIR, "figures", "truth_vs_est_norms.png"),
                  p_norms, width = 8, height = 5, dpi = 300)
}

# ---- 2) Credible-interval recovery for mu_g and beta_g (per dimension) ----
get_ci_df <- function(draws_array, true_mat, param = c("mu","beta")) {
  param <- match.arg(param)
  out <- lapply(seq_len(G), function(gk) {
    # draws_array: n_keep x G x q
    m <- apply(draws_array[, gk, , drop = FALSE], 3, qfun)   # 3 x q
    tibble::tibble(
      Species = sp_names[gk],
      dim = 1:q,
      lwr = m[1,], med = m[2,], upr = m[3,],
      mean = apply(draws_array[, gk, , drop = FALSE], 3, mean),
      truth = true_mat[gk,]
    )
  })
  dplyr::bind_rows(out) %>% dplyr::mutate(param = param)
}

if (exists("USE_SIMULATED") && isTRUE(USE_SIMULATED)) {
  mu_ci   <- get_ci_df(mu_draws,   mu_true,   "mu")
  beta_ci <- get_ci_df(beta_draws, B_true,    "beta")
  readr::write_csv(mu_ci,   file.path(OUTDIR, "tables", "mu_credible_intervals.csv"))
  readr::write_csv(beta_ci, file.path(OUTDIR, "tables", "beta_credible_intervals.csv"))
  
  # Coverage summary (overall and among non-zero truths) by Species
  cov_calc <- function(df) {
    df %>%
      dplyr::mutate(covered = (truth >= lwr & truth <= upr),
                    nonzero = abs(truth) > 1e-12) %>%
      dplyr::summarise(
        Coverage_All     = mean(covered),
        Coverage_Nonzero = ifelse(any(nonzero), mean(covered[nonzero]), NA_real_)
      )
  }
  cov_mu   <- mu_ci   %>% dplyr::group_by(Species) %>% cov_calc() %>% dplyr::mutate(Parameter="mu")
  cov_beta <- beta_ci %>% dplyr::group_by(Species) %>% cov_calc() %>% dplyr::mutate(Parameter="beta")
  cov_sig  <- {
    # sigma^2_g scalar coverage
    qs <- t(apply(sig2_draws, 2, qfun))  # G x 3
    tibble::tibble(
      Species = sp_names,
      lwr = qs[,1], upr = qs[,3],
      truth = sig2_true,
      covered = (sig2_true >= qs[,1] & sig2_true <= qs[,3])
    ) %>% dplyr::summarise(
      Coverage_All = mean(covered),
      Coverage_Nonzero = mean(covered)
    ) %>% dplyr::mutate(Species = "All", Parameter = "sigma2")
  }
  cov_all <- dplyr::bind_rows(cov_mu, cov_beta, cov_sig)
  readr::write_csv(cov_all, file.path(OUTDIR, "tables", "coverage_summary.csv"))
  
  # CI plots across dimensions
  plot_ci <- function(df, title, fname) {
    p <- ggplot2::ggplot(df, aes(x = dim, y = med, ymin = lwr, ymax = upr)) +
      ggplot2::geom_ribbon(alpha = 0.15, fill = "grey60") +
      ggplot2::geom_line(linewidth = 0.6) +
      ggplot2::geom_point(aes(y = truth), color = "red", size = 1.2) +
      ggplot2::facet_wrap(~ Species, ncol = 1, scales = "free_y") +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::labs(title = title, x = "Dimension (tangent coordinate)", y = "Value") +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
    ggplot2::ggsave(file.path(OUTDIR, "figures", fname), p, width = 7.2, height = 8.5, dpi = 300)
  }
  plot_ci(mu_ci,   "Recovery of species means (mu): 95% credible intervals vs truth",
          "mu_recovery_by_dim.png")
  plot_ci(beta_ci, "Recovery of allometric slopes (beta): 95% credible intervals vs truth",
          "beta_recovery_by_dim.png")
}

# ---- 3) Posterior densities for sigma^2_g and tau^2 with truth lines ----
dens_df <- {
  sd_long <- as.data.frame(sig2_draws)
  names(sd_long) <- sp_names
  df1 <- tidyr::pivot_longer(tibble::as_tibble(sd_long), tidyselect::everything(),
                             names_to = "Species", values_to = "value") %>%
    dplyr::mutate(param = "sigma^2_g")
  df2 <- tibble::tibble(Species = "All", value = tau2_draws, param = "tau^2")
  dplyr::bind_rows(df1, df2)
}
p_dens <- ggplot2::ggplot(dens_df, aes(x = value, y = Species, fill = Species)) +
  ggridges::geom_density_ridges(alpha = 0.85, color = "white",
                                scale = 1.2, rel_min_height = 0.01) +
  viridis::scale_fill_viridis(discrete = TRUE, end = 0.95) +
  ggplot2::facet_wrap(~ param, scales = "free_x") +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::labs(title = "Posterior densities of variance components",
                x = "Variance", y = NULL)
if (exists("USE_SIMULATED") && isTRUE(USE_SIMULATED)) {
  for (k in seq_along(sp_names)) {
    p_dens <- p_dens + ggplot2::geom_vline(xintercept = sig2_true[k], linetype = 3)
  }
  p_dens <- p_dens + ggplot2::geom_vline(xintercept = tau2_true, linetype = 2)
}
ggplot2::ggsave(file.path(OUTDIR, "figures", "sigma_tau_post_dens.png"),
                p_dens, width = 7.5, height = 5.5, dpi = 300)

# ---- 4) Site random effects recovery (||u_s|| for TRAIN sites) ----
if (exists("USE_SIMULATED") && isTRUE(USE_SIMULATED)) {
  # Posterior mean of u for TRAIN sites
  u_hat <- apply(u_draws, c(2,3), mean)  # S_tr x q
  
  # Map TRAIN sites back to global site index to fetch truth
  train_sites_chr <- as.character(sites_train)
  Slev_all <- levels(s)
  si_global <- match(train_sites_chr, Slev_all)
  u_true_train <- u_site_true[si_global, , drop = FALSE]  # S_tr x q
  
  df_u <- tibble::tibble(
    Site = train_sites_chr,
    norm_true = apply(u_true_train, 1, function(v) sqrt(sum(v^2))),
    norm_hat  = apply(u_hat,         1, function(v) sqrt(sum(v^2)))
  )
  readr::write_csv(df_u, file.path(OUTDIR, "tables", "site_u_norm_recovery.csv"))
  
  r_val <- suppressWarnings(stats::cor(df_u$norm_true, df_u$norm_hat))
  mape  <- mean(abs(df_u$norm_hat - df_u$norm_true) /
                  pmax(1e-9, abs(df_u$norm_true)))
  
  p_u <- ggplot2::ggplot(df_u, aes(x = norm_true, y = norm_hat, label = Site)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2) +
    ggplot2::geom_point(size = 2, color = "navy") +
    ggrepel::geom_text_repel(size = 3, max.overlaps = 20) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::labs(title = glue::glue("Site random effects: ||u_s|| recovery (r={num(r_val,3)}, MAPE={num(100*mape,1)}%)"),
                  x = "Truth  ||u_s||_2", y = "Posterior mean  ||u_s||_2")
  ggplot2::ggsave(file.path(OUTDIR, "figures", "site_u_norm_recovery.png"),
                  p_u, width = 7.2, height = 5.4, dpi = 300)
}

# ---- 5) PPP uniform QQ plot ----
ppp_fin <- ppc_tbl$ppp[is.finite(ppc_tbl$ppp)]
if (length(ppp_fin) > 4) {
  u <- sort(ppp_fin)
  v <- stats::ppoints(length(u))
  df_qq <- tibble::tibble(exp_unif = v, obs_ppp = u)
  p_qq <- ggplot2::ggplot(df_qq, aes(exp_unif, obs_ppp)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2) +
    ggplot2::geom_point(alpha = 0.7) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::labs(title = "PPP $p$-values: uniform Q–Q plot",
                  x = "Expected (Uniform[0,1])", y = "Observed PPP")
  ggplot2::ggsave(file.path(OUTDIR, "figures", "ppp_qq.png"),
                  p_qq, width = 6.2, height = 5, dpi = 300)
}

# ---- 6) Classification without reject + ROC/AUC by species ----
if (n_te > 0) {
  # No-reject confusion
  pred_nr <- factor(sp_names[max.col(post_test, ties.method = "first")], levels = sp_names)
  cm_nr <- as.data.frame(table(True = sp_test, Pred = pred_nr))
  readr::write_csv(cm_nr, file.path(OUTDIR, "tables", "confusion_no_reject.csv"))
  
  p_cm_nr <- ggplot2::ggplot(cm_nr, aes(Pred, True, fill = Freq)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(aes(label = Freq), color = "white", size = 4) +
    ggplot2::scale_fill_viridis_c(end = 0.95) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::labs(title = "Confusion Matrix (TEST) — no reject",
                  x = "Predicted", y = "True")
  ggplot2::ggsave(file.path(OUTDIR, "figures", "confusion_no_reject.png"),
                  p_cm_nr, width = 7, height = 5, dpi = 300)
  
  # ROC/AUC (one-vs-rest per species)
  valid <- apply(post_test, 1, function(r) all(is.finite(r)))
  auc_tbl <- lapply(seq_along(sp_names), function(k) {
    y_true <- as.integer(sp_test[valid] == sp_names[k])
    score  <- post_test[valid, k]
    if (length(unique(y_true)) == 2) {
      roc_k <- pROC::roc(response = y_true, predictor = score, quiet = TRUE)
      data.frame(Species = sp_names[k], AUC = as.numeric(pROC::auc(roc_k)))
    } else {
      data.frame(Species = sp_names[k], AUC = NA_real_)
    }
  }) %>% dplyr::bind_rows()
  readr::write_csv(auc_tbl, file.path(OUTDIR, "tables", "roc_auc_by_species.csv"))
  
  roc_list <- lapply(seq_along(sp_names), function(k) {
    y_true <- as.integer(sp_test[valid] == sp_names[k])
    score  <- post_test[valid, k]
    if (length(unique(y_true)) == 2) pROC::roc(y_true, score, quiet = TRUE) else NULL
  })
  roc_df <- purrr::map2_dfr(roc_list, sp_names, function(rc, nm) {
    if (is.null(rc)) return(NULL)
    data.frame(FPR = 1 - rc$specificities, TPR = rc$sensitivities, Species = nm)
  })
  if (nrow(roc_df)) {
    p_roc <- ggplot2::ggplot(roc_df, aes(FPR, TPR, color = Species)) +
      ggplot2::geom_line(linewidth = 1.1) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2) +
      viridis::scale_color_viridis(discrete = TRUE, end = 0.95) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::labs(title = "ROC curves (TEST one-vs-rest)",
                    x = "False positive rate", y = "True positive rate")
    ggplot2::ggsave(file.path(OUTDIR, "figures", "roc_test_by_species.png"),
                    p_roc, width = 7.2, height = 5.4, dpi = 300)
  }
  
  # Compare metrics with vs without reject
  acc_nr  <- mean(sp_test[valid] == pred_nr[valid])
  rej_rate <- mean(is.na(pmax) | pmax < (if (exists("t_star")) t_star else 0.8))
  metrics_compare <- tibble::tibble(
    Setting       = c("No reject", "Reject (<=20%)"),
    Accuracy      = c(acc_nr, if (exists("metrics")) metrics$Accuracy[1] else NA_real_),
    RejectionRate = c(0,      if (exists("metrics")) metrics$RejectionRate[1] else rej_rate)
  )
  readr::write_csv(metrics_compare, file.path(OUTDIR, "tables", "test_metrics_compare.csv"))
}

# ---- 7) Accuracy–rejection trade-off curve (marks t*) ----
if (n_te > 0) {
  if (!exists("acc_df")) {
    grid_t <- seq(0.5, 0.99, by = 0.01)
    acc_fun2 <- function(t) {
      pmax_loc <- apply(post_test, 1, function(r) if (all(is.finite(r))) max(r) else NA_real_)
      keep <- !is.na(pmax_loc) & (pmax_loc >= t)
      if (!any(keep)) return(c(acc = NA_real_, rej = 1))
      pred_loc <- factor(sp_names[max.col(post_test, ties.method = "first")], levels = sp_names)
      c(acc = mean(sp_test[keep] == pred_loc[keep], na.rm = TRUE),
        rej = mean(!keep))
    }
    acc_mat <- sapply(grid_t, acc_fun2)
    acc_df  <- tibble::tibble(t = grid_t, acc = acc_mat["acc",], rej = acc_mat["rej",])
  }
  if (!exists("t_star") || is.na(t_star)) {
    tmp <- acc_df %>% dplyr::filter(rej <= 0.20) %>% dplyr::arrange(dplyr::desc(acc)) %>% dplyr::slice(1)
    t_star <- if (nrow(tmp)) tmp$t else 0.8
  }
  p_tr <- ggplot2::ggplot(acc_df, aes(x = rej, y = acc)) +
    ggplot2::geom_line(linewidth = 1.1) +
    ggplot2::geom_point(data = acc_df %>% dplyr::filter(abs(t - t_star) < 1e-8),
                        aes(x = rej, y = acc), size = 3) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::labs(title = glue::glue("Accuracy vs rejection (dot at t*={round(t_star,2)})"),
                  x = "Rejection rate", y = "Accuracy among retained")
  ggplot2::ggsave(file.path(OUTDIR, "figures", "reject_tradeoff.png"),
                  p_tr, width = 6.8, height = 4.8, dpi = 300)
}

message("Extra simulation outputs written (figures + tables).")



