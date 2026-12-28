# ==============================================================================
# RIVER LOIRE PHYTOPLANKTON BIODIVERSITY-ECOSYSTEM FUNCTIONING (BEF) ANALYSIS
# Reproducible Master Analysis & Publication Figures Script
# ==============================================================================
# Workflow overview:
#   0. Configuration, package checks, helper functions & publication theme
#   1. Data import, validation, dominance checks, RUE metrics & DIN:TP summary
#   2. Exploratory one-way ANOVAs (year, season, station)
#   3. Environmental PCA, variance partitioning & Figure 5 (Tables S6-S7)
#   4. Environmental-gradient corCAR1 LMMs, diagnostics & Figures 6, S6 (Tables S8, S11)
#   5. Primary BEF GAM selection, concurvity, k-sensitivity & Figures 4, S1 (Table 1; Tables S1-S3)
#   6. Joint (S + d) GAM comparison, standardised effect sizes & Figure S4 (Table S9)
#   7. Dominance-RUE curve shape, first derivatives, thresholds & Figure S5 (Table S10)
#   8. Spatiotemporal autocorrelation diagnostics & sensitivity (Tables S4-S5; Figure S3)
#   9. RUE ratio decomposition, ratio-free ANCOVA & biomass-proxy validation
#  10. Longitudinal spatial GAM profiles: Figures 2, 3 & S2
#  11. Ecological group contributions to richness, dominance & RUE (Figure S7)
#  12. Session information export for reproducibility
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CONFIGURATION, PACKAGES, HELPER FUNCTIONS & PUBLICATION THEME
# ------------------------------------------------------------------------------
set.seed(123)

# Relative directory configuration (supports running from repository root)
DATA_DIR    <- if (dir.exists("data")) "data" else "."
OUT_TABLES  <- file.path("outputs", "tables")
OUT_FIGURES <- file.path("outputs", "figures")

dir.create(OUT_TABLES,  recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIGURES, recursive = TRUE, showWarnings = FALSE)

data_path <- function(filename) file.path(DATA_DIR, filename)
tab_path  <- function(filename) file.path(OUT_TABLES, filename)
fig_path  <- function(filename) file.path(OUT_FIGURES, filename)

# Required CRAN packages
req_packages <- c(
  "dplyr", "tidyr", "tibble", "readxl", "ggplot2", "patchwork",
  "vegan", "mgcv", "nlme", "lme4", "glmmTMB", "ape", "DHARMa"
)

missing_pkgs <- req_packages[!vapply(req_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing required R packages: ", paste(missing_pkgs, collapse = ", "), "\n",
    "Install them with:\n  install.packages(c(",
    paste(sprintf('"%s"', missing_pkgs), collapse = ", "), "))",
    call. = FALSE
  )
}

invisible(lapply(req_packages, function(pkg) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}))

# Verify required input files exist before running
required_files <- c(
  "Loire_com_zero.csv",
  "Loire_biom_zero.csv",
  "Loire_env.csv",
  "loire_3_year_chemistry.csv",
  "Loire_BAE_taxa_classification_aa.xlsx"
)
missing_files <- required_files[!file.exists(data_path(required_files))]
if (length(missing_files) > 0) {
  stop(
    "Missing input data file(s) in '", DATA_DIR, "': ",
    paste(missing_files, collapse = ", "),
    call. = FALSE
  )
}

# --- Reusable helper functions ---

# Format p-values for console summary tables
fmt_p <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("<0.001***")
  if (p < 0.01)  return(sprintf("%.3f**", p))
  if (p < 0.05)  return(sprintf("%.3f*", p))
  sprintf("%.3f", p)
}

# Calculate Berger-Parker dominance (d = A_max / A) and identity of dominant taxon
calc_berger_parker <- function(comm_df) {
  comm_mat  <- as.matrix(comm_df)
  total_n   <- rowSums(comm_mat, na.rm = TRUE)
  max_n     <- apply(comm_mat, 1, max, na.rm = TRUE)
  bp_index  <- ifelse(total_n > 0, max_n / total_n, NA_real_)
  dom_idx   <- max.col(comm_mat, ties.method = "first")
  dom_taxon <- ifelse(total_n > 0, colnames(comm_mat)[dom_idx], NA_character_)
  
  tibble::tibble(
    sample_id   = rownames(comm_mat),
    bp_index    = bp_index,
    dominant_sp = dom_taxon
  )
}

# Inverse-distance Moran's I along 1D longitudinal river distance (km)
calc_moran_1d <- function(res_vec, dist_km) {
  ok <- is.finite(res_vec) & is.finite(dist_km)
  res_vec <- res_vec[ok]
  dist_km <- dist_km[ok]
  if (length(res_vec) < 6 || length(unique(dist_km)) < 6 || stats::sd(res_vec) == 0) {
    return(c(I = NA_real_, p = NA_real_))
  }
  dmat <- as.matrix(stats::dist(dist_km))
  wmat <- ifelse(dmat > 0, 1 / dmat, 0)
  mi   <- tryCatch(ape::Moran.I(res_vec, wmat, scaled = TRUE), error = function(e) NULL)
  if (is.null(mi)) return(c(I = NA_real_, p = NA_real_))
  c(I = mi$observed, p = mi$p.value)
}

# Cap GAM basis dimension safely below number of unique covariate values
safe_k <- function(x, req = 6, min_k = 3) {
  k <- min(req, length(unique(x[is.finite(x)])) - 1)
  if (k < min_k) stop("Too few unique predictor values for a smooth.")
  as.integer(k)
}

# Population-averaged REML GAM predictions with unconditional pointwise 95% CIs,
# averaged across observed (section, month_f, year_f) combinations while excluding s(station)
make_adj_pred <- function(mod, dat, pred, n = 200) {
  x_seq <- seq(min(dat[[pred]], na.rm = TRUE),
               max(dat[[pred]], na.rm = TRUE),
               length.out = n)
  
  cov_tab <- dat %>%
    dplyr::count(section, month_f, year_f, name = "wt") %>%
    dplyr::mutate(wt = wt / sum(wt))
  cov_tab$station <- factor(levels(dat$station)[1], levels = levels(dat$station))
  if ("rkm" %in% names(dat)) {
    cov_tab$rkm <- stats::median(dat$rkm, na.rm = TRUE)
  }
  
  station_cols <- unlist(lapply(mod$smooth, function(sm) {
    if (identical(sm$label, "s(station)")) sm$first.para:sm$last.para else integer(0)
  }))
  
  beta <- stats::coef(mod)
  Vb   <- stats::vcov(mod, unconditional = TRUE)
  
  do.call(rbind, lapply(x_seq, function(xv) {
    nd <- cov_tab
    nd[[pred]] <- xv
    Xp <- stats::predict(mod, newdata = nd, type = "lpmatrix", newdata.guaranteed = TRUE)
    if (length(station_cols) > 0) Xp[, station_cols] <- 0
    xbar <- as.numeric(crossprod(cov_tab$wt, Xp))
    fit  <- sum(xbar * beta)
    se   <- sqrt(as.numeric(t(xbar) %*% Vb %*% xbar))
    data.frame(x = xv, fit = fit, lower = fit - 1.96 * se, upper = fit + 1.96 * se)
  }))
}

# Brown-Forsythe test (median-centred Levene test, base R)
brown_forsythe_test <- function(res_vec, grp_fac) {
  meds <- tapply(res_vec, grp_fac, stats::median, na.rm = TRUE)
  z    <- abs(res_vec - meds[as.character(grp_fac)])
  av   <- stats::anova(stats::lm(z ~ grp_fac))
  c(F = av$`F value`[1], p = av$`Pr(>F)`[1])
}

# Sample skewness and excess kurtosis
calc_moments <- function(x) {
  x  <- x[is.finite(x)]
  xc <- x - mean(x)
  s  <- stats::sd(x)
  c(skew = mean((xc / s)^3), kurt_excess = mean((xc / s)^4) - 3)
}

# Base-R multivariate normal sampler via eigendecomposition
rmvn_safe <- function(n, mu, V) {
  eig  <- eigen(V, symmetric = TRUE)
  vals <- pmax(eig$values, 0)
  L    <- eig$vectors %*% diag(sqrt(vals), nrow = length(vals))
  Z    <- matrix(stats::rnorm(n * length(mu)), nrow = length(mu), ncol = n)
  t(mu + L %*% Z)
}

# --- Shared publication palette & ggplot2 theme ---
pal_year <- c(
  "2009" = "#0072B2",
  "2010" = "#E69F00",
  "2011" = "#009E73"
)

theme_pub <- theme_bw(base_size = 11) +
  theme(
    panel.grid       = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.65),
    axis.title       = element_text(size = 11.5, colour = "black"),
    axis.text        = element_text(size = 9.5, colour = "black"),
    axis.ticks       = element_line(colour = "black", linewidth = 0.45),
    plot.title       = element_text(face = "bold", size = 12.5, hjust = 0),
    legend.position  = "bottom",
    legend.title     = element_text(size = 10.5, face = "bold"),
    legend.text      = element_text(size = 10),
    legend.key.width = unit(1.1, "cm"),
    plot.margin      = margin(t = 6, r = 8, b = 6, l = 6)
  )

# ------------------------------------------------------------------------------
# 1. DATA IMPORT, VALIDATION, DOMINANCE CHECKS & MASTER DATASET
# ------------------------------------------------------------------------------
com  <- read.csv2(data_path("Loire_com_zero.csv"), header = TRUE, row.names = 1)
biom <- read.csv2(data_path("Loire_biom_zero.csv"), header = TRUE, row.names = 1)
env  <- read.csv2(data_path("Loire_env.csv"), header = TRUE)
chem <- read.csv2(data_path("loire_3_year_chemistry.csv"), header = TRUE)

# Validate community matrices and align biomass rows to abundance rows by sample ID
stopifnot(all(vapply(com, is.numeric, logical(1))))
stopifnot(all(vapply(biom, is.numeric, logical(1))))
if (!identical(rownames(com), rownames(biom))) {
  warning("Row order differs between abundance and biomass matrices; aligning biomass to abundance.")
  biom <- biom[match(rownames(com), rownames(biom)), , drop = FALSE]
}

env$code    <- as.numeric(env$code)
chem$din_mg <- chem$no3_mg + chem$no2_mg + chem$nh4_mg

# --- 1A. Dominance metric validation: Berger-Parker d vs. 1 - J ---
bp_abu  <- calc_berger_parker(com)  %>% dplyr::rename(bp_abu = bp_index,  dom_sp_abu = dominant_sp)
bp_biom <- calc_berger_parker(biom) %>% dplyr::rename(bp_biom = bp_index, dom_sp_biom = dominant_sp)

richness_vec <- vegan::specnumber(com)
shannon_vec  <- vegan::diversity(com, index = "shannon")
pielou_j_vec <- ifelse(richness_vec > 1, shannon_vec / log(richness_vec), NA_real_)

diversity_check <- tibble::tibble(
  sample_id  = rownames(com),
  richness_S = richness_vec,
  dom_1minJ  = 1 - pielou_j_vec
) %>%
  dplyr::left_join(bp_abu,  by = "sample_id") %>%
  dplyr::left_join(bp_biom, by = "sample_id")

cat("\n--- DOMINANCE INDICES SUMMARY & SPEARMAN CORRELATIONS ---\n")
print(summary(diversity_check[, c("richness_S", "dom_1minJ", "bp_abu", "bp_biom")]))
print(round(
  stats::cor(diversity_check[, c("richness_S", "dom_1minJ", "bp_abu", "bp_biom")],
             use = "pairwise.complete.obs", method = "spearman"),
  3
))
cat("\nTop 10 most frequently dominant taxa (abundance-based Berger-Parker):\n")
print(
  diversity_check %>%
    dplyr::count(dom_sp_abu, sort = TRUE) %>%
    dplyr::slice_head(n = 10)
)

# --- 1B. Build unified master dataset 'r' ---
com_mat <- as.matrix(com)
r <- data.frame(row.names = rownames(com))

r$totabu    <- rowSums(com_mat, na.rm = TRUE)
r$totbiom   <- rowSums(as.matrix(biom), na.rm = TRUE)
r$S         <- diversity_check$richness_S
r$d_bp      <- diversity_check$bp_abu       # Abundance-based Berger-Parker dominance
r$d_bp_biom <- diversity_check$bp_biom      # Biomass-based Berger-Parker dominance
r$dom_taxon <- diversity_check$dom_sp_abu

# Match environmental metadata
mch_env   <- match(rownames(com), env$code)
r$rkm     <- env$rkm[mch_env]
r$stat    <- env$stat[mch_env]
r$station <- factor(env$stat[mch_env])
r$month   <- env$month[mch_env]
r$year    <- env$year[mch_env]
r$chl_ug  <- env$chl_uncorr[mch_env]        # Chlorophyll-a in ug L-1 (= mg m-3)
r$tp_mg   <- env$tp[mch_env]                # Total phosphorus in mg L-1
r$tn_mg   <- env$tn[mch_env]                # Total nitrogen in mg L-1
r$turb    <- env$turb[mch_env]

# Match water-chemistry records via Year_Station_Month key
chem$match_key <- paste(chem$year, chem$station, chem$month, sep = "_")
r$match_key    <- paste(r$year, r$stat, r$month, sep = "_")
mch_chem       <- match(r$match_key, chem$match_key)

# Verify TP and TN units between env and chemistry tables (expected ratio ~ 1.0)
tp_ratio <- stats::median(r$tp_mg / chem$tp_mg[mch_chem], na.rm = TRUE)
tn_ratio <- stats::median(r$tn_mg / chem$tn_mg[mch_chem], na.rm = TRUE)
cat(sprintf("\nUnit verification (median env/chem ratio; expected ~1.0): TP = %.3f, TN = %.3f\n",
            tp_ratio, tn_ratio))
if (is.finite(tp_ratio) && (tp_ratio > 10 || tp_ratio < 0.1)) {
  warning("env$tp scale differs from chem$tp_mg by >10x; verify units before conversion.")
}
if (is.finite(tn_ratio) && (tn_ratio > 10 || tn_ratio < 0.1)) {
  warning("env$tn scale differs from chem$tn_mg by >10x; verify units before conversion.")
}

# Convert TP and TN from mg L-1 to ug L-1 for dimensionless mass-ratio RUE
r$tp_ug  <- r$tp_mg * 1000
r$tn_ug  <- r$tn_mg * 1000
r$din_mg <- chem$din_mg[mch_chem]
r$srp_mg <- chem$srp_mg[mch_chem]

# Dimensionless mass ratios:
#   RUE_TP = Chl-a [ug L-1] / TP [ug L-1]
#   RUE_TN = Chl-a [ug L-1] / TN [ug L-1]
#   DIN:TP = DIN [mg L-1] / TP [mg L-1]
r$rue_tp    <- ifelse(r$chl_ug > 0 & r$tp_ug > 0, r$chl_ug / r$tp_ug, NA_real_)
r$rue_tn    <- ifelse(r$chl_ug > 0 & r$tn_ug > 0, r$chl_ug / r$tn_ug, NA_real_)
r$din_tp    <- ifelse(r$din_mg > 0 & r$tp_mg > 0, r$din_mg / r$tp_mg, NA_real_)
r$ln_rue_tp <- log(r$rue_tp)
r$ln_rue_tn <- log(r$rue_tn)
r$ln_din_tp <- log(r$din_tp)

# Log-transformed physicochemical covariates (Figure S2)
r$ln_tn    <- log(chem$tn_mg[mch_chem])
r$ln_tp    <- log(chem$tp_mg[mch_chem])
r$ln_din   <- log(chem$din_mg[mch_chem])
r$ln_srp   <- log(chem$srp_mg[mch_chem])
r$ln_turb  <- log(chem$turbidity[mch_chem])
r$raw_disc <- chem$discharge[mch_chem]

# Categorical spatial and temporal predictors (March-October growing season)
r$section <- factor(
  ifelse(r$stat < 9, "upper", ifelse(r$stat < 17, "middle", "lower")),
  levels = c("upper", "middle", "lower")
)
r$season <- factor(
  ifelse(r$month %in% 3:5, "spring",
         ifelse(r$month %in% 6:8, "summer",
                ifelse(r$month %in% 9:10, "autumn", NA_character_))),
  levels = c("spring", "summer", "autumn")
)
r$year_f  <- factor(r$year)
r$month_f <- factor(r$month)

# Retain finite March-October observations for modelling
valid_rows <- r$month >= 3 & r$month <= 10 &
  is.finite(r$ln_rue_tp) & is.finite(r$ln_rue_tn) &
  is.finite(r$ln_din_tp) & is.finite(r$rkm) &
  is.finite(r$d_bp) & is.finite(r$S)

r_mod <- r[valid_rows, , drop = FALSE]
r_mod$station <- droplevels(r_mod$station)

cat(sprintf("\nTotal samples: %d | Retained for modelling (Mar-Oct): %d | Excluded: %d\n",
            nrow(r), nrow(r_mod), sum(!valid_rows)))
print(summary(r_mod[, c("chl_ug", "tp_ug", "tn_ug", "rue_tp", "rue_tn",
                        "ln_rue_tp", "ln_rue_tn", "S", "d_bp")]))

# --- 1C. Stoichiometric summary: DIN:TP (mass & molar), SRP & DIN by section/year ---
summ_stoich_block <- function(dat, grp_label) {
  d <- dat %>%
    dplyr::mutate(
      din_tp_mass  = ifelse(is.finite(din_mg) & is.finite(tp_mg) & tp_mg > 0, din_mg / tp_mg, NA_real_),
      din_tp_molar = din_tp_mass * (30.974 / 14.007)
    ) %>%
    dplyr::filter(is.finite(din_tp_mass))
  
  data.frame(
    Group          = grp_label,
    N              = nrow(d),
    DIN_TP_med     = round(stats::median(d$din_tp_mass), 1),
    DIN_TP_IQR     = sprintf("%.1f-%.1f", stats::quantile(d$din_tp_mass, 0.25), stats::quantile(d$din_tp_mass, 0.75)),
    DIN_TP_range   = sprintf("%.1f-%.1f", min(d$din_tp_mass), max(d$din_tp_mass)),
    Molar_med      = round(stats::median(d$din_tp_molar), 1),
    Pct_gt_3.4     = round(mean(d$din_tp_mass > 3.4) * 100, 1),
    SRP_med_ugL    = round(stats::median(d$srp_mg, na.rm = TRUE) * 1000, 1),
    SRP_IQR_ugL    = sprintf("%.1f-%.1f",
                             stats::quantile(d$srp_mg, 0.25, na.rm = TRUE) * 1000,
                             stats::quantile(d$srp_mg, 0.75, na.rm = TRUE) * 1000),
    Pct_SRP_lt10ug = round(mean(d$srp_mg < 0.010, na.rm = TRUE) * 100, 1),
    DIN_med_mgL    = round(stats::median(d$din_mg, na.rm = TRUE), 2),
    DIN_IQR_mgL    = sprintf("%.2f-%.2f",
                             stats::quantile(d$din_mg, 0.25, na.rm = TRUE),
                             stats::quantile(d$din_mg, 0.75, na.rm = TRUE)),
    Pct_DIN_lt0.1  = round(mean(d$din_mg < 0.100, na.rm = TRUE) * 100, 1),
    stringsAsFactors = FALSE
  )
}

stoich_summary <- dplyr::bind_rows(
  summ_stoich_block(r_mod, "Overall (All reaches)"),
  dplyr::bind_rows(lapply(levels(r_mod$section), function(s) {
    summ_stoich_block(dplyr::filter(r_mod, section == s), paste("Section:", s))
  })),
  dplyr::bind_rows(lapply(levels(r_mod$year_f), function(y) {
    summ_stoich_block(dplyr::filter(r_mod, year_f == y), paste("Year:", y))
  }))
)
cat("\n--- STOICHIOMETRIC SUMMARY: DIN:TP (MASS & MOLAR), SRP & DIN ---\n")
print(stoich_summary, row.names = FALSE)
write.csv(stoich_summary, tab_path("Table_Aux_DIN_TP_Summary.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. EXPLORATORY ONE-WAY ANOVA SUMMARY
# ------------------------------------------------------------------------------
run_anova_p <- function(data, response, factor_name) {
  form <- stats::as.formula(paste(response, "~", factor_name))
  dat  <- data[is.finite(data[[response]]) & !is.na(data[[factor_name]]), ]
  if (nrow(dat) < 3) return(NA_real_)
  summary(stats::aov(form, data = dat))[[1]][1, "Pr(>F)"]
}

resp_map <- c(
  "S"         = "S",
  "d_bp"      = "d_bp",
  "ln_rue_tp" = "ln(RUE_TP)",
  "ln_rue_tn" = "ln(RUE_TN)"
)

anova_summary <- do.call(rbind, lapply(names(resp_map), function(v) {
  data.frame(
    Response = unname(resp_map[v]),
    Year     = fmt_p(run_anova_p(r_mod, v, "year_f")),
    Season   = fmt_p(run_anova_p(r_mod, v, "season")),
    Station  = fmt_p(run_anova_p(r_mod, v, "station")),
    stringsAsFactors = FALSE
  )
}))
cat("\n--- ONE-WAY ANOVA SUMMARY TABLE ---\n")
print(anova_summary, row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. ENVIRONMENTAL PCA, VARIANCE PARTITIONING & FIGURE 5 (TABLES S6-S7)
# ------------------------------------------------------------------------------
env_vars <- c("discharge", "water_temperature", "turbidity", "cond_us",
              "do_mg", "doc_mg", "din_mg", "tp_mg")
log_vars <- c("discharge", "turbidity", "cond_us", "doc_mg", "din_mg", "tp_mg")

# Strictly match March-October growing-season window (N = 447 complete env rows)
chem_pca <- chem %>%
  dplyr::filter(month >= 3, month <= 10) %>%
  dplyr::filter(dplyr::if_all(dplyr::all_of(env_vars), ~ !is.na(.x)))

env_trans <- chem_pca[, env_vars]
env_trans[log_vars] <- lapply(env_trans[log_vars], log1p)

# Primary 8-variable PCA
pca <- vegan::rda(env_trans, scale = TRUE)
eig <- vegan::eigenvals(pca)
variance_explained <- eig / sum(eig) * 100

pca_scores <- as.data.frame(vegan::scores(pca, display = "sites", choices = 1:4, scaling = 1))
names(pca_scores) <- c("Env_PC1", "Env_PC2", "Env_PC3", "Env_PC4")
chem_pca_scores <- dplyr::bind_cols(chem_pca, pca_scores)

# Table S6: Eigenvalues & exact Pearson correlation loadings (PC1-PC4)
pca_eigen_table <- data.frame(
  Axis           = names(eig),
  Eigenvalue     = round(as.numeric(eig), 3),
  Variance_pct   = round(as.numeric(variance_explained), 1),
  Cumulative_pct = round(cumsum(as.numeric(variance_explained)), 1)
)
load_mat <- round(stats::cor(env_trans, pca_scores), 3)
pca_loadings_table <- data.frame(Variable = rownames(load_mat), load_mat, row.names = NULL)

cat("\n--- TABLE S6a: MARCH-OCTOBER PCA EIGENVALUES (N =", nrow(chem_pca), ") ---\n")
print(pca_eigen_table, row.names = FALSE)
cat("\n--- TABLE S6b: MARCH-OCTOBER PCA CORRELATION LOADINGS (PC1-PC4) ---\n")
print(pca_loadings_table, row.names = FALSE)

write.csv(pca_eigen_table,    tab_path("Table_S6a_PCA_Eigenvalues.csv"), row.names = FALSE)
write.csv(pca_loadings_table, tab_path("Table_S6b_PCA_Loadings.csv"),    row.names = FALSE)

# Longitudinal correlation of PC1
cat("\n--- SPEARMAN CORRELATION: PC1 vs. LONGITUDINAL DISTANCE ---\n")
print(stats::cor.test(chem_pca_scores$Env_PC1, chem_pca_scores$distancefs,
                      method = "spearman", exact = FALSE))

# 7-variable TP-free sensitivity PCA (check against mathematical coupling with RUE_TP)
env_vars_notp <- setdiff(env_vars, "tp_mg")
pca_notp      <- vegan::rda(env_trans[, env_vars_notp, drop = FALSE], scale = TRUE)
pc1_notp_raw  <- as.numeric(vegan::scores(pca_notp, display = "sites", choices = 1, scaling = 1))
if (stats::cor(pc1_notp_raw, chem_pca_scores$Env_PC1) < 0) pc1_notp_raw <- -pc1_notp_raw
chem_pca_scores$Env_PC1_notp <- pc1_notp_raw

cat(sprintf("\nTP-free PCA (7 vars): PC1 variance = %.1f%% | r(PC1_full, PC1_notp) = %.4f\n",
            100 * vegan::eigenvals(pca_notp)[1] / sum(vegan::eigenvals(pca_notp)),
            stats::cor(chem_pca_scores$Env_PC1, chem_pca_scores$Env_PC1_notp)))

# Table S7: Multivariate variance partitioning (vegan::varpart) & per-axis linear decomposition
chem_vp <- chem_pca_scores %>%
  dplyr::mutate(
    season = factor(
      dplyr::case_when(
        month %in% 3:5  ~ "spring",
        month %in% 6:8  ~ "summer",
        month %in% 9:10 ~ "autumn",
        TRUE            ~ NA_character_
      ),
      levels = c("spring", "summer", "autumn")
    ),
    year_f = factor(year)
  )

vp_env <- vegan::varpart(scale(env_trans), ~ distancefs, ~ season, ~ year_f, data = chem_vp)
cat("\n--- TABLE S7a: MULTIVARIATE VARIANCE PARTITIONING (ADJ. R2) ---\n")
print(vp_env$part$indfract)

decompose_pc_axis <- function(y, dat, label) {
  m_full <- stats::lm(y ~ distancefs + season + year_f, data = dat)
  ss_tot <- sum((y - mean(y))^2)
  d1     <- stats::drop1(m_full, test = "F")
  terms  <- c("distancefs", "season", "year_f")
  data.frame(
    Axis          = label,
    Factor        = terms,
    Unique_R2_pct = round(d1[terms, "Sum of Sq"] / ss_tot * 100, 1),
    F_val         = round(d1[terms, "F value"], 2),
    p_val         = ifelse(d1[terms, "Pr(>F)"] < 0.001, "<0.001", sprintf("%.4f", d1[terms, "Pr(>F)"])),
    Total_R2_pct  = round(summary(m_full)$r.squared * 100, 1),
    stringsAsFactors = FALSE
  )
}

axis_decomp_tab <- rbind(
  decompose_pc_axis(chem_vp$Env_PC1, chem_vp, "PC1"),
  decompose_pc_axis(chem_vp$Env_PC2, chem_vp, "PC2")
)
cat("\n--- TABLE S7b: PER-AXIS LINEAR DECOMPOSITION (PC1 & PC2) ---\n")
print(axis_decomp_tab, row.names = FALSE)
write.csv(axis_decomp_tab, tab_path("Table_S7_PCA_Variance_Decomposition.csv"), row.names = FALSE)

# --- Figure 5: PCA biplot & PC1 vs. longitudinal distance ---
site_scores <- as.data.frame(vegan::scores(pca, display = "sites", choices = 1:2, scaling = 2))
site_scores$year <- factor(chem_pca$year)

vectors <- as.data.frame(vegan::scores(pca, display = "species", choices = 1:2, scaling = 2))
vectors$variable <- dplyr::recode(
  rownames(vectors),
  "water_temperature" = "water temperature",
  "cond_us"           = "conductivity",
  "do_mg"             = "DO",
  "discharge"         = "discharge",
  "din_mg"            = "DIN",
  "doc_mg"            = "DOC",
  "tp_mg"             = "TP",
  "turbidity"         = "turbidity"
)

# Label placement with targeted offsets to prevent overlap with arrow heads
vectors$vjust_val <- -0.5
vectors$hjust_val <- 0.5
vectors$nudge_x   <- 0.00
vectors$nudge_y   <- 0.00

vectors$vjust_val[vectors$variable == "discharge"] <- -0.7
vectors$hjust_val[vectors$variable == "discharge"] <- 0.85
vectors$nudge_y[vectors$variable == "discharge"]   <- 0.12

vectors$vjust_val[vectors$variable == "DIN"] <- 1.6
vectors$nudge_y[vectors$variable == "DIN"]   <- -0.10

vectors$hjust_val[vectors$variable == "conductivity"] <- 0.0
vectors$vjust_val[vectors$variable == "conductivity"] <- 0.4
vectors$nudge_x[vectors$variable == "conductivity"]   <- 0.14

vectors$hjust_val[vectors$variable == "water temperature"] <- 0.30
vectors$vjust_val[vectors$variable == "water temperature"] <- 1.2
vectors$nudge_x[vectors$variable == "water temperature"]   <- 0.08
vectors$nudge_y[vectors$variable == "water temperature"]   <- -0.10

vectors$vjust_val[vectors$variable == "DO"] <- 0.2
vectors$nudge_y[vectors$variable == "DO"]   <- -0.08

vectors$hjust_val[vectors$variable %in% c("TP", "DOC", "turbidity")] <- -0.15
vectors$vjust_val[vectors$variable %in% c("TP", "DOC", "turbidity")] <- 0.5

sp_pc1    <- stats::cor.test(chem_pca_scores$Env_PC1, chem_pca_scores$distancefs,
                             method = "spearman", exact = FALSE)
p_sp_expr <- if (sp_pc1$p.value < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == %.3f", sp_pc1$p.value)
pc1_annot <- paste0("list(rho == ", sprintf("%.2f", sp_pc1$estimate), ", ", p_sp_expr, ")")

p_pca <- ggplot(site_scores, aes(x = PC1, y = PC2)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey65", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey65", linewidth = 0.45) +
  geom_point(aes(colour = year), alpha = 0.45, size = 1.6) +
  geom_segment(
    data = vectors,
    aes(x = 0, y = 0, xend = PC1, yend = PC2),
    inherit.aes = FALSE,
    arrow = arrow(length = unit(0.2, "cm")),
    colour = "black", linewidth = 0.55
  ) +
  geom_text(
    data = vectors,
    aes(x = PC1 + nudge_x, y = PC2 + nudge_y, label = variable,
        vjust = vjust_val, hjust = hjust_val),
    inherit.aes = FALSE,
    size = 3.2, fontface = "bold"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.14, 0.14))) +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.12))) +
  scale_colour_manual(name = "observed samples", values = pal_year) +
  guides(colour = guide_legend(override.aes = list(alpha = 0.9, size = 2.2))) +
  labs(
    x = paste0("PC1 (", round(variance_explained[1], 1), "%)"),
    y = paste0("PC2 (", round(variance_explained[2], 1), "%)"),
    title = "A"
  ) +
  theme_pub

p_dist <- ggplot(chem_pca_scores, aes(x = distancefs, y = Env_PC1)) +
  geom_point(aes(colour = factor(year)), alpha = 0.40, size = 1.6) +
  geom_smooth(
    method = "lm", formula = y ~ x, se = TRUE, level = 0.95,
    colour = "black", fill = "grey35", alpha = 0.25, linewidth = 1.0
  ) +
  annotate("text", x = -Inf, y = Inf, label = pc1_annot, parse = TRUE,
           hjust = -0.08, vjust = 1.5, size = 3.2) +
  scale_colour_manual(name = "observed samples", values = pal_year) +
  guides(colour = guide_legend(override.aes = list(alpha = 0.9, size = 2.2))) +
  labs(x = "distance from source (km)", y = "environmental PC1 score", title = "B") +
  theme_pub

pca_combined <- (p_pca | p_dist) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(fig_path("Figure_5_PCA_Distance.png"), plot = pca_combined,
       width = 210, height = 105, units = "mm", dpi = 600, bg = "white")
ggsave(fig_path("Figure_5_PCA_Distance.pdf"), plot = pca_combined,
       width = 210, height = 105, units = "mm", bg = "white")

# ------------------------------------------------------------------------------
# 4. ENVIRONMENTAL-GRADIENT LMMs (corCAR1), DIAGNOSTICS & FIGURES 6, S6
# ------------------------------------------------------------------------------
response_data <- r_mod %>% dplyr::select(match_key, section, S, d_bp, ln_rue_tp, ln_rue_tn)

chem_pca_mod <- chem_pca_scores %>%
  dplyr::left_join(response_data, by = "match_key") %>%
  dplyr::mutate(
    station    = factor(station),
    year_f     = factor(year),
    month_f    = factor(month, levels = 3:10),
    time_month = (year - min(year)) * 12 + month,
    PC1_z      = as.numeric(scale(Env_PC1)),
    PC2_z      = as.numeric(scale(Env_PC2)),
    PC1_notp_z = as.numeric(scale(Env_PC1_notp))
  ) %>%
  dplyr::arrange(station, time_month)

# Primary LMMs with continuous-time AR(1) residual correlation (nlme::lme + corCAR1)
fit_corcar1_lmm <- function(resp_col, data) {
  d <- data %>%
    dplyr::filter(is.finite(.data[[resp_col]]), is.finite(PC1_z), !is.na(station)) %>%
    dplyr::arrange(station, time_month) %>%
    as.data.frame()
  
  f_lme   <- stats::as.formula(paste(resp_col, "~ PC1_z + year_f"))
  m0_ml   <- nlme::lme(f_lme, random = ~ 1 | station, data = d, method = "ML")
  m1_ml   <- nlme::lme(f_lme, random = ~ 1 | station,
                       correlation = nlme::corCAR1(form = ~ time_month | station),
                       data = d, method = "ML")
  m1_reml <- stats::update(m1_ml, method = "REML")
  
  # Uncorrelated lme4 fit retained strictly for pre-correction autocorrelation diagnostics
  m_base_lmer <- lme4::lmer(stats::as.formula(paste(resp_col, "~ PC1_z + year_f + (1 | station)")),
                            data = d, REML = TRUE)
  
  av    <- stats::anova(m1_reml, type = "marginal")
  lrt_p <- stats::anova(m0_ml, m1_ml)$`p-value`[2]
  
  meta <- data.frame(
    Response  = resp_col,
    N         = nrow(d),
    phi_CAR1  = round(as.numeric(stats::coef(m1_reml$modelStruct$corStruct, unconstrained = FALSE)), 3),
    delta_AIC = round(stats::AIC(m0_ml) - stats::AIC(m1_ml), 1),
    LRT_p     = ifelse(lrt_p < 0.001, "<0.001", sprintf("%.4f", lrt_p)),
    Year_F    = round(av["year_f", "F-value"], 2),
    Year_p    = ifelse(av["year_f", "p-value"] < 0.001, "<0.001",
                       sprintf("%.4f", av["year_f", "p-value"])),
    stringsAsFactors = FALSE
  )
  
  list(model = m1_reml, base_lmer = m_base_lmer, data = d, resp = resp_col, meta = meta)
}

lmm_list <- list(
  S      = fit_corcar1_lmm("S",         chem_pca_mod),
  d_bp   = fit_corcar1_lmm("d_bp",      chem_pca_mod),
  RUE_TP = fit_corcar1_lmm("ln_rue_tp", chem_pca_mod),
  RUE_TN = fit_corcar1_lmm("ln_rue_tn", chem_pca_mod)
)

# Table S8a: Autocorrelation LRT/AIC comparison & year effects
table_s8a <- do.call(rbind, lapply(lmm_list, `[[`, "meta"))
rownames(table_s8a) <- NULL
cat("\n--- TABLE S8a: corCAR1 LMM MODEL IMPROVEMENT & YEAR EFFECTS ---\n")
print(table_s8a, row.names = FALSE)
write.csv(table_s8a, tab_path("Table_S8a_LMM_corCAR1_Meta.csv"), row.names = FALSE)

# Table S8b: Five corCAR1 sensitivity specifications (full, TP-free, multi-axis, within-between)
run_lmm_sensitivity_specs <- function(resp_col, label) {
  d <- chem_pca_mod %>%
    dplyr::filter(is.finite(.data[[resp_col]]), is.finite(PC1_z), !is.na(station)) %>%
    dplyr::group_by(station) %>%
    dplyr::mutate(
      PC1_btw      = mean(PC1_z),
      PC1_wth      = PC1_z - PC1_btw,
      PC1_notp_btw = mean(PC1_notp_z),
      PC1_notp_wth = PC1_notp_z - PC1_notp_btw
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(station, time_month) %>%
    as.data.frame()
  
  fit_one <- function(rhs, term, spec) {
    m  <- nlme::lme(stats::as.formula(paste(resp_col, "~", rhs)),
                    random = ~ 1 | station,
                    correlation = nlme::corCAR1(form = ~ time_month | station),
                    data = d, method = "REML")
    tt <- summary(m)$tTable[term, ]
    data.frame(
      Response = label, Spec = spec, Term = term,
      Beta  = round(tt["Value"], 4),
      SE    = round(tt["Std.Error"], 4),
      t_val = round(tt["t-value"], 2),
      p_val = ifelse(tt["p-value"] < 0.001, "<0.001", sprintf("%.4f", tt["p-value"])),
      stringsAsFactors = FALSE
    )
  }
  
  rbind(
    fit_one("PC1_z + year_f",                       "PC1_z",        "1. Primary (8-var PCA)"),
    fit_one("PC1_notp_z + year_f",                  "PC1_notp_z",   "2. TP-free (7-var PCA)"),
    fit_one("PC1_z + PC2_z + year_f",               "PC1_z",        "3. Multi-axis (PC1 + PC2)"),
    fit_one("PC1_z + PC2_z + year_f",               "PC2_z",        "3. Multi-axis (PC1 + PC2)"),
    fit_one("PC1_btw + PC1_wth + year_f",           "PC1_btw",      "4. Within-Between (8-var)"),
    fit_one("PC1_btw + PC1_wth + year_f",           "PC1_wth",      "4. Within-Between (8-var)"),
    fit_one("PC1_notp_btw + PC1_notp_wth + year_f", "PC1_notp_btw", "5. Within-Between (TP-free)"),
    fit_one("PC1_notp_btw + PC1_notp_wth + year_f", "PC1_notp_wth", "5. Within-Between (TP-free)")
  )
}

table_s8b <- rbind(
  run_lmm_sensitivity_specs("S",         "S"),
  run_lmm_sensitivity_specs("d_bp",      "d_bp"),
  run_lmm_sensitivity_specs("ln_rue_tp", "ln(RUE_TP)"),
  run_lmm_sensitivity_specs("ln_rue_tn", "ln(RUE_TN)")
)
cat("\n--- TABLE S8b: corCAR1 LMM SENSITIVITY & WITHIN-BETWEEN DECOMPOSITION ---\n")
print(table_s8b, row.names = FALSE)
write.csv(table_s8b, tab_path("Table_S8b_LMM_Sensitivity_corCAR1.csv"), row.names = FALSE)

# Cross-check: same-date spatial exponential correlation along rkm via glmmTMB
lmm_spatial_tmb <- do.call(rbind, lapply(names(resp_map), function(rc) {
  d <- chem_pca_mod %>%
    dplyr::filter(is.finite(.data[[rc]]), is.finite(PC1_z), !is.na(station)) %>%
    dplyr::mutate(
      ym      = factor(paste(year, sprintf("%02d", month), sep = "_")),
      rkm_100 = round(distancefs / 100, 4),
      pos_rkm = glmmTMB::numFactor(rkm_100, rep(0, dplyr::n()))
    ) %>%
    as.data.frame()
  
  m_tmb <- tryCatch(
    glmmTMB::glmmTMB(
      stats::as.formula(paste(rc, "~ PC1_z + year_f + month_f + (1 | station) + exp(pos_rkm + 0 | ym)")),
      data = d, REML = TRUE,
      control = glmmTMB::glmmTMBControl(optimizer = stats::optim, optArgs = list(method = "BFGS"))
    ),
    error = function(e) NULL
  )
  ok <- !is.null(m_tmb) && isTRUE(m_tmb$sdr$pdHess)
  tt <- if (ok) summary(m_tmb)$coefficients$cond["PC1_z", ] else rep(NA_real_, 4)
  data.frame(
    Response = unname(resp_map[rc]),
    Beta_PC1 = round(tt[1], 4), SE = round(tt[2], 4), z_val = round(tt[3], 2),
    p_val    = ifelse(is.na(tt[4]), "NA", ifelse(tt[4] < 0.001, "<0.001", sprintf("%.4f", tt[4]))),
    Status   = ifelse(ok, "Converged", "Non-PD Hessian"),
    stringsAsFactors = FALSE
  )
}))
cat("\n--- CROSS-CHECK: glmmTMB SPATIAL EXPONENTIAL (rkm_100 | ym) + MONTH ---\n")
print(lmm_spatial_tmb, row.names = FALSE)

# --- Figure 6: Primary corCAR1 LMM marginal predictions with 95% CIs ---
predict_lme_marginal <- function(mod, dat, n = 200) {
  x_seq   <- seq(min(dat$PC1_z, na.rm = TRUE), max(dat$PC1_z, na.rm = TRUE), length.out = n)
  yr_levs <- levels(dat$year_f)
  beta    <- nlme::fixef(mod)
  Vb      <- stats::vcov(mod)
  tt_rhs  <- stats::delete.response(stats::terms(mod))
  
  do.call(rbind, lapply(x_seq, function(xv) {
    nd   <- data.frame(PC1_z = xv, year_f = factor(yr_levs, levels = yr_levs))
    X    <- stats::model.matrix(tt_rhs, data = nd)
    xbar <- colMeans(X)
    fit  <- sum(xbar * beta)
    se   <- sqrt(as.numeric(t(xbar) %*% Vb %*% xbar))
    data.frame(x = xv, fit = fit, lower = fit - 1.96 * se, upper = fit + 1.96 * se)
  }))
}

plot_lme_panel <- function(lmm_obj, y_label, panel_letter, digits = 3) {
  mod   <- lmm_obj$model
  dat   <- lmm_obj$data
  tt    <- summary(mod)$tTable
  slope <- tt["PC1_z", "Value"]
  se    <- tt["PC1_z", "Std.Error"]
  tval  <- tt["PC1_z", "t-value"]
  pval  <- tt["PC1_z", "p-value"]
  
  vc_mat    <- nlme::VarCorr(mod)
  var_stat  <- as.numeric(vc_mat["(Intercept)", "Variance"])
  var_resid <- as.numeric(vc_mat["Residual",    "Variance"])
  var_fixed <- stats::var(as.numeric(stats::predict(mod, level = 0)))
  r2_m      <- var_fixed / (var_fixed + var_stat + var_resid)
  r2_c      <- (var_fixed + var_stat) / (var_fixed + var_stat + var_resid)
  phi_val   <- as.numeric(stats::coef(mod$modelStruct$corStruct, unconstrained = FALSE))
  
  p_expr <- if (pval < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == %.3f", pval)
  fmt_d  <- paste0("%.", digits, "f")
  
  stat_expr <- paste0(
    "atop(",
    "list(beta == ", sprintf(fmt_d, slope), " %+-% ", sprintf(fmt_d, se),
    ", italic(t) == ", sprintf("%.2f", tval), ", ", p_expr, "),",
    "list(italic(R)[m]^2 == ", sprintf("%.2f", r2_m),
    ", italic(R)[c]^2 == ", sprintf("%.2f", r2_c),
    ", phi == ", sprintf("%.2f", phi_val), "))"
  )
  
  pred <- predict_lme_marginal(mod, dat)
  
  ggplot() +
    geom_point(
      data = dat,
      aes(x = PC1_z, y = .data[[lmm_obj$resp]], colour = year_f),
      alpha = 0.35, size = 1.4
    ) +
    geom_ribbon(
      data = pred,
      aes(x = x, ymin = lower, ymax = upper),
      fill = "grey35", alpha = 0.25, colour = NA, show.legend = FALSE
    ) +
    geom_line(
      data = pred,
      aes(x = x, y = fit),
      colour = "black", linewidth = 1.05,
      linetype = ifelse(pval < 0.05, "solid", "dashed"),
      show.legend = FALSE
    ) +
    annotate("text", x = Inf, y = Inf, label = stat_expr, parse = TRUE,
             hjust = 1.05, vjust = 1.25, size = 2.95) +
    scale_colour_manual(name = "observed samples", values = pal_year) +
    guides(colour = guide_legend(override.aes = list(alpha = 0.9, size = 2.2))) +
    labs(x = "standardised environmental PC1", y = y_label, title = panel_letter) +
    theme_pub
}

lmm_fig <- (
  plot_lme_panel(lmm_list$S,      "taxonomic richness (S)",  "A", digits = 2) |
    plot_lme_panel(lmm_list$d_bp,   "community dominance (d)", "B", digits = 3)
) / (
  plot_lme_panel(lmm_list$RUE_TP, expression(ln(RUE[TP])),   "C", digits = 3) |
    plot_lme_panel(lmm_list$RUE_TN, expression(ln(RUE[TN])),   "D", digits = 3)
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(fig_path("Figure_6_LMM_PC1_Effects.png"), plot = lmm_fig,
       width = 195, height = 175, units = "mm", dpi = 600, bg = "white")
ggsave(fig_path("Figure_6_LMM_PC1_Effects.pdf"), plot = lmm_fig,
       width = 195, height = 175, units = "mm", bg = "white")

# --- 4B. Full LMM coefficients, non-linearity/interaction tests & diagnostics (Table S11, Fig S6) ---
fit_lme_safe <- function(fixed_form, dat, method = "REML", weights = NULL) {
  cl <- bquote(
    nlme::lme(
      fixed       = .(fixed_form),
      random      = ~ 1 | station,
      correlation = nlme::corCAR1(form = ~ time_month | station),
      weights     = .(weights),
      data        = dat,
      method      = .(method),
      control     = nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)
    )
  )
  eval(cl)
}

run_lmm_full_diagnostics <- function(resp_col, resp_label) {
  d <- chem_pca_mod %>%
    dplyr::filter(is.finite(.data[[resp_col]]), is.finite(PC1_z), !is.na(station), !is.na(year_f)) %>%
    dplyr::mutate(
      year_f  = droplevels(factor(year_f)),
      station = droplevels(factor(station)),
      section = droplevels(factor(section))
    ) %>%
    dplyr::arrange(station, time_month) %>%
    as.data.frame()
  
  sd_y <- stats::sd(d[[resp_col]])
  
  # A. Primary additive corCAR1 LMM (ML & REML) + pairwise year contrast
  f_L1    <- stats::as.formula(paste(resp_col, "~ PC1_z + year_f"))
  m1_ml   <- fit_lme_safe(f_L1, d, method = "ML")
  m1_reml <- fit_lme_safe(f_L1, d, method = "REML")
  
  tt    <- summary(m1_reml)$tTable
  ci    <- nlme::intervals(m1_reml, which = "fixed")$fixed
  Vb    <- stats::vcov(m1_reml)
  bf    <- nlme::fixef(m1_reml)
  df_yr <- unname(m1_reml$fixDF$X["year_f2011"])
  
  c_diff <- unname(bf["year_f2011"] - bf["year_f2010"])
  c_se   <- sqrt(Vb["year_f2011", "year_f2011"] + Vb["year_f2010", "year_f2010"] -
                   2 * Vb["year_f2011", "year_f2010"])
  c_t    <- c_diff / c_se
  c_p    <- 2 * stats::pt(-abs(c_t), df = df_yr)
  t_crit <- stats::qt(0.975, df = df_yr)
  
  vc_mat    <- nlme::VarCorr(m1_reml)
  var_stat  <- as.numeric(vc_mat["(Intercept)", "Variance"])
  var_resid <- as.numeric(vc_mat["Residual",    "Variance"])
  var_fixed <- stats::var(as.numeric(stats::predict(m1_reml, level = 0)))
  r2_marg   <- var_fixed / (var_fixed + var_stat + var_resid)
  r2_cond   <- (var_fixed + var_stat) / (var_fixed + var_stat + var_resid)
  phi_val   <- as.numeric(stats::coef(m1_reml$modelStruct$corStruct, unconstrained = FALSE))
  
  term_map <- c(
    "(Intercept)" = "Intercept (2009 ref.)",
    "PC1_z"       = "PC1_z (per 1 SD)",
    "year_f2010"  = "Year 2010 vs. 2009",
    "year_f2011"  = "Year 2011 vs. 2009"
  )
  
  coef_rows <- data.frame(
    Response  = resp_label,
    Term      = unname(term_map[rownames(tt)]),
    Beta      = round(tt[, "Value"], 4),
    SE        = round(tt[, "Std.Error"], 4),
    CI95_lo   = round(ci[, "lower"], 4),
    CI95_hi   = round(ci[, "upper"], 4),
    Beta_stdY = round(tt[, "Value"] / sd_y, 3),
    df        = as.integer(tt[, "DF"]),
    t_val     = round(tt[, "t-value"], 2),
    p_val     = ifelse(tt[, "p-value"] < 0.001, "<0.001", sprintf("%.4f", tt[, "p-value"])),
    stringsAsFactors = FALSE
  )
  coef_rows$Beta_stdY[1] <- NA_real_
  
  contrast_row <- data.frame(
    Response  = resp_label,
    Term      = "Year 2011 vs. 2010 (contrast)",
    Beta      = round(c_diff, 4),
    SE        = round(c_se, 4),
    CI95_lo   = round(c_diff - t_crit * c_se, 4),
    CI95_hi   = round(c_diff + t_crit * c_se, 4),
    Beta_stdY = round(c_diff / sd_y, 3),
    df        = as.integer(df_yr),
    t_val     = round(c_t, 2),
    p_val     = ifelse(c_p < 0.001, "<0.001", sprintf("%.4f", c_p)),
    stringsAsFactors = FALSE
  )
  
  full_coefs <- dplyr::bind_rows(coef_rows, contrast_row) %>%
    dplyr::mutate(
      SD_Y       = round(sd_y, 3),
      Sigma_stat = round(sqrt(var_stat), 4),
      Sigma_res  = round(sqrt(var_resid), 4),
      Phi_CAR1   = round(phi_val, 3),
      R2_marg    = round(r2_marg, 3),
      R2_cond    = round(r2_cond, 3)
    )
  
  # B. Non-linearity & PC1_z x year_f interaction tests (ML AIC + REML tests)
  f_L2 <- stats::as.formula(paste(resp_col, "~ PC1_z * year_f"))
  f_L3 <- stats::as.formula(paste(resp_col, "~ PC1_z + I(PC1_z^2) + year_f"))
  f_L4 <- stats::as.formula(paste(resp_col, "~ (PC1_z + I(PC1_z^2)) * year_f"))
  f_L5 <- stats::as.formula(paste(resp_col, "~ s(PC1_z, k = 6, bs = 'tp') + year_f"))
  
  m2_ml   <- fit_lme_safe(f_L2, d, method = "ML")
  m2_reml <- fit_lme_safe(f_L2, d, method = "REML")
  m3_ml   <- fit_lme_safe(f_L3, d, method = "ML")
  m3_reml <- fit_lme_safe(f_L3, d, method = "REML")
  m4_ml   <- fit_lme_safe(f_L4, d, method = "ML")
  
  m5_gamm_ml <- mgcv::gamm(
    f_L5, random = list(station = ~ 1),
    correlation = nlme::corCAR1(form = ~ time_month | station),
    data = d, method = "ML"
  )
  m5_gamm_reml <- mgcv::gamm(
    f_L5, random = list(station = ~ 1),
    correlation = nlme::corCAR1(form = ~ time_month | station),
    data = d, method = "REML"
  )
  
  lrt_int  <- stats::anova(m1_ml, m2_ml)
  lrt_quad <- stats::anova(m1_ml, m3_ml)
  lrt_qi   <- stats::anova(m1_ml, m4_ml)
  
  av_L2 <- stats::anova(m2_reml, type = "marginal")
  tt_L3 <- summary(m3_reml)$tTable["I(PC1_z^2)", ]
  st_L5 <- summary(m5_gamm_reml$gam)$s.table["s(PC1_z)", ]
  
  bf2   <- nlme::fixef(m2_reml)
  b2009 <- bf2["PC1_z"]
  b2010 <- bf2["PC1_z"] + bf2["PC1_z:year_f2010"]
  b2011 <- bf2["PC1_z"] + bf2["PC1_z:year_f2011"]
  
  model_list_ml <- list(
    "L1: PC1_z + year (primary)"     = m1_ml,
    "L2: PC1_z * year (interaction)" = m2_ml,
    "L3: PC1_z + PC1_z^2 + year"     = m3_ml,
    "L4: (PC1_z + PC1_z^2) * year"   = m4_ml,
    "L5: s(PC1_z, k=6) + year GAMM"  = m5_gamm_ml$lme
  )
  
  notes_vec <- c(
    sprintf("Primary linear slope = %.3f +/- %.3f", tt["PC1_z", "Value"], tt["PC1_z", "Std.Error"]),
    sprintf("Inter. F = %.2f (p = %.4f); slopes 09/10/11 = %.3f / %.3f / %.3f",
            av_L2["PC1_z:year_f", "F-value"], av_L2["PC1_z:year_f", "p-value"],
            b2009, b2010, b2011),
    sprintf("Quad term = %.4f +/- %.4f (t = %.2f, p = %.4f)",
            tt_L3["Value"], tt_L3["Std.Error"], tt_L3["t-value"], tt_L3["p-value"]),
    sprintf("LRT vs L1: chi2 = %.2f, p = %.4f", lrt_qi$L.Ratio[2], lrt_qi$`p-value`[2]),
    sprintf("GAMM s(PC1_z): edf = %.2f, F = %.2f, p = %.4g",
            st_L5["edf"], st_L5["F"], st_L5["p-value"])
  )
  
  lrt_p_vec <- c(NA_real_, lrt_int$`p-value`[2], lrt_quad$`p-value`[2], lrt_qi$`p-value`[2], NA_real_)
  
  comp_tab <- data.frame(
    Response         = resp_label,
    Model            = names(model_list_ml),
    df_ML            = vapply(model_list_ml, function(m) round(as.numeric(attr(stats::logLik(m), "df")), 1), numeric(1)),
    logLik_ML        = vapply(model_list_ml, function(m) round(as.numeric(stats::logLik(m)), 2), numeric(1)),
    AIC_ML           = vapply(model_list_ml, function(m) round(stats::AIC(m), 2), numeric(1)),
    LRT_p_vs_L1      = ifelse(is.na(lrt_p_vec), "-",
                              ifelse(lrt_p_vec < 0.001, "<0.001", sprintf("%.4f", lrt_p_vec))),
    Key_Test_Summary = notes_vec,
    stringsAsFactors = FALSE
  )
  rownames(comp_tab) <- NULL
  comp_tab$Delta_AIC_vs_L1   <- round(comp_tab$AIC_ML - comp_tab$AIC_ML[1], 2)
  comp_tab$Delta_AIC_vs_best <- round(comp_tab$AIC_ML - min(comp_tab$AIC_ML), 2)
  comp_tab$Weight            <- round(exp(-0.5 * comp_tab$Delta_AIC_vs_best) /
                                        sum(exp(-0.5 * comp_tab$Delta_AIC_vs_best)), 3)
  
  # C. Residual normality & homoscedasticity diagnostics (normalized residuals)
  r_norm   <- as.numeric(stats::resid(m1_reml, type = "normalized"))
  fit_val  <- as.numeric(stats::fitted(m1_reml))
  sw       <- stats::shapiro.test(r_norm)
  moms     <- calc_moments(r_norm)
  bp_fit   <- summary(stats::lm(I(r_norm^2) ~ fit_val))
  bp_pc1   <- summary(stats::lm(I(r_norm^2) ~ d$PC1_z))
  bf_yr    <- brown_forsythe_test(r_norm, d$year_f)
  bf_sec   <- brown_forsythe_test(r_norm, d$section)
  sd_by_yr <- tapply(r_norm, d$year_f, stats::sd)
  
  diag_row <- data.frame(
    Response        = resp_label,
    N               = nrow(d),
    Shapiro_W       = round(as.numeric(sw$statistic), 4),
    Shapiro_p       = ifelse(sw$p.value < 0.001, "<0.001", sprintf("%.4f", sw$p.value)),
    Skewness        = round(moms["skew"], 3),
    Excess_Kurtosis = round(moms["kurt_excess"], 3),
    Pct_abs_gt3     = round(mean(abs(r_norm) > 3) * 100, 2),
    BP_fitted_slope = round(bp_fit$coefficients[2, 1], 3),
    BP_fitted_p     = ifelse(bp_fit$coefficients[2, 4] < 0.001, "<0.001", sprintf("%.4f", bp_fit$coefficients[2, 4])),
    BP_PC1_p        = ifelse(bp_pc1$coefficients[2, 4] < 0.001, "<0.001", sprintf("%.4f", bp_pc1$coefficients[2, 4])),
    BF_Year_F       = round(bf_yr["F"], 2),
    BF_Year_p       = ifelse(bf_yr["p"] < 0.001, "<0.001", sprintf("%.4f", bf_yr["p"])),
    SD_res_09_10_11 = sprintf("%.2f / %.2f / %.2f", sd_by_yr["2009"], sd_by_yr["2010"], sd_by_yr["2011"]),
    BF_Section_F    = round(bf_sec["F"], 2),
    BF_Section_p    = ifelse(bf_sec["p"] < 0.001, "<0.001", sprintf("%.4f", bf_sec["p"])),
    stringsAsFactors = FALSE
  )
  
  # D. Heteroscedasticity-weighted & bounded-response transformation sensitivity
  m_vi_ml   <- tryCatch(fit_lme_safe(f_L1, d, method = "ML",   weights = nlme::varIdent(form = ~ 1 | year_f)), error = function(e) NULL)
  m_vi_reml <- tryCatch(fit_lme_safe(f_L1, d, method = "REML", weights = nlme::varIdent(form = ~ 1 | year_f)), error = function(e) NULL)
  m_vp_ml   <- tryCatch(fit_lme_safe(f_L1, d, method = "ML",   weights = nlme::varPower(form = ~ fitted(.))),   error = function(e) NULL)
  m_vp_reml <- tryCatch(fit_lme_safe(f_L1, d, method = "REML", weights = nlme::varPower(form = ~ fitted(.))),   error = function(e) NULL)
  
  extract_sens_row <- function(spec_lbl, m_ml_obj, m_reml_obj, ref_ml) {
    if (is.null(m_ml_obj) || is.null(m_reml_obj)) {
      return(data.frame(Response = resp_label, Spec = spec_lbl, Delta_AIC_vs_L1 = NA_real_,
                        LRT_p = "fail", PC1_beta = NA_real_, PC1_SE = NA_real_, PC1_p = "fail",
                        Year_F = NA_real_, Year_p = "fail", stringsAsFactors = FALSE))
    }
    tts  <- summary(m_reml_obj)$tTable["PC1_z", ]
    avs  <- stats::anova(m_reml_obj, type = "marginal")["year_f", ]
    daic <- if (!is.null(ref_ml)) round(stats::AIC(m_ml_obj) - stats::AIC(ref_ml), 2) else NA_real_
    lp   <- if (!is.null(ref_ml)) {
      pv <- stats::anova(ref_ml, m_ml_obj)$`p-value`[2]
      ifelse(pv < 0.001, "<0.001", sprintf("%.4f", pv))
    } else "-"
    data.frame(
      Response        = resp_label,
      Spec            = spec_lbl,
      Delta_AIC_vs_L1 = daic,
      LRT_p           = lp,
      PC1_beta        = round(tts["Value"], 4),
      PC1_SE          = round(tts["Std.Error"], 4),
      PC1_p           = ifelse(tts["p-value"] < 0.001, "<0.001", sprintf("%.4f", tts["p-value"])),
      Year_F          = round(avs["F-value"], 2),
      Year_p          = ifelse(avs["p-value"] < 0.001, "<0.001", sprintf("%.4f", avs["p-value"])),
      stringsAsFactors = FALSE
    )
  }
  
  sens_rows <- dplyr::bind_rows(
    extract_sens_row("Homoscedastic primary (L1)", m1_ml, m1_reml, NULL),
    extract_sens_row("Heteroscedastic: varIdent(year)", m_vi_ml, m_vi_reml, m1_ml),
    extract_sens_row("Heteroscedastic: varPower(fitted)", m_vp_ml, m_vp_reml, m1_ml)
  )
  
  if (resp_col == "d_bp") {
    d_tr    <- dplyr::mutate(d, logit_d = stats::qlogis(d_bp), log_d = log(d_bp))
    m_logit <- fit_lme_safe(logit_d ~ PC1_z + year_f, d_tr, method = "REML")
    m_logd  <- fit_lme_safe(log_d   ~ PC1_z + year_f, d_tr, method = "REML")
    sw_lg   <- stats::shapiro.test(as.numeric(stats::resid(m_logit, type = "normalized")))
    sw_ln   <- stats::shapiro.test(as.numeric(stats::resid(m_logd,  type = "normalized")))
    sens_rows <- dplyr::bind_rows(
      sens_rows,
      extract_sens_row(sprintf("Transformed: logit(d_bp) [SW p=%s]",
                               ifelse(sw_lg$p.value < 0.001, "<0.001", sprintf("%.3f", sw_lg$p.value))),
                       m_logit, m_logit, NULL),
      extract_sens_row(sprintf("Transformed: ln(d_bp) [SW p=%s]",
                               ifelse(sw_ln$p.value < 0.001, "<0.001", sprintf("%.3f", sw_ln$p.value))),
                       m_logd, m_logd, NULL)
    )
  }
  
  diag_df <- data.frame(
    Response = resp_label, fitted = fit_val, r_norm = r_norm,
    PC1_z = d$PC1_z, year_f = d$year_f, section = d$section,
    stringsAsFactors = FALSE
  )
  
  list(full_coefs = full_coefs, comp_tab = comp_tab, diag_row = diag_row,
       sens_rows = sens_rows, diag_df = diag_df)
}

lmm_diag_res   <- mapply(run_lmm_full_diagnostics, names(resp_map), unname(resp_map), SIMPLIFY = FALSE)
tab_s11_coefs  <- dplyr::bind_rows(lapply(lmm_diag_res, `[[`, "full_coefs"))
tab_s11_comp   <- dplyr::bind_rows(lapply(lmm_diag_res, `[[`, "comp_tab"))
tab_s11_diag   <- dplyr::bind_rows(lapply(lmm_diag_res, `[[`, "diag_row"))
tab_s11_sens   <- dplyr::bind_rows(lapply(lmm_diag_res, `[[`, "sens_rows"))

cat("\n--- TABLE S11a: FULL corCAR1 LMM FIXED EFFECTS & YEAR CONTRASTS ---\n")
print(tab_s11_coefs, row.names = FALSE)
cat("\n--- TABLE S11b: NON-LINEARITY & PC1 x YEAR INTERACTION COMPARISON ---\n")
print(tab_s11_comp, row.names = FALSE)
cat("\n--- TABLE S11c: NORMALIZED RESIDUAL NORMALITY & HOMOSCEDASTICITY ---\n")
print(tab_s11_diag, row.names = FALSE)
cat("\n--- TABLE S11d: HETEROSCEDASTICITY & TRANSFORMATION SENSITIVITY ---\n")
print(tab_s11_sens, row.names = FALSE)

write.csv(tab_s11_coefs, tab_path("Table_S11a_LMM_Full_Coefs.csv"),         row.names = FALSE)
write.csv(tab_s11_comp,  tab_path("Table_S11b_LMM_Nonlin_Interact.csv"),    row.names = FALSE)
write.csv(tab_s11_diag,  tab_path("Table_S11c_LMM_Residual_Diag.csv"),      row.names = FALSE)
write.csv(tab_s11_sens,  tab_path("Table_S11d_LMM_Hetero_Sensitivity.csv"), row.names = FALSE)

# --- Figure S6: LMM residual normality & homoscedasticity diagnostics (12 panels) ---
make_diag_row_plots <- function(res_obj, row_title) {
  df <- res_obj$diag_df
  dr <- res_obj$diag_row
  
  p_qq <- ggplot(df, aes(sample = r_norm)) +
    stat_qq(size = 1.1, alpha = 0.55, colour = "#0072B2") +
    stat_qq_line(colour = "#D55E00", linewidth = 0.7, linetype = "dashed") +
    annotate("text", x = -Inf, y = Inf, hjust = -0.06, vjust = 1.35, size = 2.7,
             label = sprintf("W = %.3f, p = %s\nskew = %.2f", dr$Shapiro_W, dr$Shapiro_p, dr$Skewness)) +
    labs(x = "Theoretical quantiles", y = "Normalized residuals", title = paste0(row_title, ": Q-Q")) +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 9.5))
  
  p_vf <- ggplot(df, aes(x = fitted, y = r_norm)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_point(size = 1.1, alpha = 0.45, colour = "#0072B2") +
    geom_smooth(method = "loess", formula = y ~ x, se = TRUE, colour = "#D55E00",
                fill = "#D55E00", alpha = 0.15, linewidth = 0.7) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.06, vjust = 1.35, size = 2.7,
             label = sprintf("BP(fit) p = %s", dr$BP_fitted_p)) +
    labs(x = "Fitted values", y = "Normalized residuals", title = "Residuals vs. fitted") +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 9.5))
  
  p_yr <- ggplot(df, aes(x = year_f, y = r_norm, fill = year_f)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_boxplot(alpha = 0.55, outlier.size = 0.9, width = 0.55) +
    scale_fill_manual(values = pal_year, guide = "none") +
    annotate("text", x = -Inf, y = Inf, hjust = -0.06, vjust = 1.35, size = 2.7,
             label = sprintf("BF(year) p = %s", dr$BF_Year_p)) +
    labs(x = "Sampling year", y = "Normalized residuals", title = "Residuals by year") +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 9.5))
  
  p_qq | p_vf | p_yr
}

fig_s6 <-
  make_diag_row_plots(lmm_diag_res$S,         "A. Richness (S)") /
  make_diag_row_plots(lmm_diag_res$d_bp,      "B. Dominance (d)") /
  make_diag_row_plots(lmm_diag_res$ln_rue_tp, "C. ln(RUE_TP)") /
  make_diag_row_plots(lmm_diag_res$ln_rue_tn, "D. ln(RUE_TN)")

ggsave(fig_path("Figure_S6_LMM_Diagnostics.png"),
       plot = fig_s6, width = 190, height = 230, units = "mm", dpi = 600, bg = "white")

# ------------------------------------------------------------------------------
# 5. PRIMARY BEF GAM SELECTION, DIAGNOSTICS & FIGURES 4, S1 (TABLE 1; S1-S3)
# ------------------------------------------------------------------------------
fit_rue_candidates <- function(data, response, predictor, focal_k = 6, rkm_k = 6) {
  req_cols <- c(response, predictor, "rkm", "station", "section", "month", "month_f", "year_f")
  dat <- data[stats::complete.cases(data[, req_cols]), req_cols, drop = FALSE]
  dat$station <- droplevels(factor(dat$station))
  dat$section <- droplevels(factor(dat$section))
  dat$month_f <- droplevels(factor(dat$month_f))
  dat$year_f  <- droplevels(factor(dat$year_f))
  
  k_f <- safe_k(dat[[predictor]], req = focal_k)
  k_r <- safe_k(dat$rkm, req = rkm_k)
  
  base_form <- "section + s(station, bs = 're') + ti(month_f, year_f, bs = c('re', 're'))"
  
  models <- list(
    null       = mgcv::gam(stats::as.formula(paste(response, "~", base_form)), data = dat, method = "ML"),
    linear     = mgcv::gam(stats::as.formula(paste(response, "~", predictor, "+", base_form)), data = dat, method = "ML"),
    smooth     = mgcv::gam(stats::as.formula(paste0(response, " ~ s(", predictor, ", k=", k_f, ") + ", base_form)), data = dat, method = "ML"),
    null_rkm   = mgcv::gam(stats::as.formula(paste0(response, " ~ s(rkm, k=", k_r, ") + ", base_form)), data = dat, method = "ML"),
    linear_rkm = mgcv::gam(stats::as.formula(paste0(response, " ~ ", predictor, " + s(rkm, k=", k_r, ") + ", base_form)), data = dat, method = "ML"),
    smooth_rkm = mgcv::gam(stats::as.formula(paste0(response, " ~ s(", predictor, ", k=", k_f, ") + s(rkm, k=", k_r, ") + ", base_form)), data = dat, method = "ML")
  )
  
  aic_tab <- data.frame(
    model = names(models),
    df    = vapply(models, function(m) attr(stats::logLik(m), "df"), numeric(1)),
    AIC   = vapply(models, stats::AIC, numeric(1)),
    stringsAsFactors = FALSE
  )
  aic_tab$delta_AIC <- aic_tab$AIC - min(aic_tab$AIC)
  aic_tab$weight    <- exp(-0.5 * aic_tab$delta_AIC) / sum(exp(-0.5 * aic_tab$delta_AIC))
  aic_tab <- aic_tab[order(aic_tab$AIC), ]
  rownames(aic_tab) <- NULL
  
  # Parsimony rule: among models with delta_AIC < 2, select simplest structure
  complexity_order <- c("null", "linear", "smooth", "null_rkm", "linear_rkm", "smooth_rkm")
  supported <- aic_tab$model[aic_tab$delta_AIC < 2]
  best_name <- complexity_order[complexity_order %in% supported][1]
  
  final_reml <- stats::update(models[[best_name]], method = "REML")
  
  list(
    response       = response,
    predictor      = predictor,
    data           = dat,
    AIC            = aic_tab,
    selected_model = best_name,
    final          = final_reml,
    concurvity     = mgcv::concurvity(final_reml, full = TRUE)
  )
}

rue_mods <- list(
  tp_S    = fit_rue_candidates(r_mod, "ln_rue_tp", "S"),
  tn_S    = fit_rue_candidates(r_mod, "ln_rue_tn", "S"),
  tp_d_bp = fit_rue_candidates(r_mod, "ln_rue_tp", "d_bp"),
  tn_d_bp = fit_rue_candidates(r_mod, "ln_rue_tn", "d_bp")
)

# --- Table 1: Final GAM summary (N, AIC, delta-AIC, SE & 95% CI) ---
summarize_gam_result <- function(mod_obj) {
  m          <- mod_obj$final
  s          <- summary(m)
  sel        <- mod_obj$selected_model
  pred       <- mod_obj$predictor
  n_obs      <- nrow(mod_obj$data)
  resp_label <- ifelse(mod_obj$response == "ln_rue_tp", "ln(RUE_TP)", "ln(RUE_TN)")
  pred_label <- ifelse(pred == "S", "Taxonomic richness (S)", "Community dominance (d)")
  
  aic_tab   <- mod_obj$AIC
  sel_row   <- aic_tab[aic_tab$model == sel, , drop = FALSE]
  null_row  <- aic_tab[aic_tab$model == "null", , drop = FALSE]
  aic_val   <- round(sel_row$AIC[1], 2)
  dAIC_best <- round(sel_row$delta_AIC[1], 2)
  dAIC_null <- round(null_row$AIC[1] - sel_row$AIC[1], 2)
  wt_val    <- round(sel_row$weight[1], 3)
  
  if (sel %in% c("linear", "linear_rkm")) {
    est    <- s$p.table[pred, "Estimate"]
    se     <- s$p.table[pred, "Std. Error"]
    stat   <- s$p.table[pred, "t value"]
    pval   <- s$p.table[pred, "Pr(>|t|)"]
    rel    <- "Linear"
    eff    <- sprintf("%.4f", est)
    se_str <- sprintf("%.4f", se)
    ci_str <- sprintf("[%.4f, %.4f]", est - 1.96 * se, est + 1.96 * se)
    tstr   <- sprintf("t = %.2f", stat)
  } else if (sel %in% c("smooth", "smooth_rkm")) {
    srow   <- paste0("s(", pred, ")")
    edf    <- s$s.table[srow, "edf"]
    ref_df <- s$s.table[srow, "Ref.df"]
    fval   <- s$s.table[srow, "F"]
    pval   <- s$s.table[srow, "p-value"]
    rel    <- "Non-linear smooth"
    eff    <- sprintf("edf = %.2f (Ref.df = %.2f)", edf, ref_df)
    se_str <- "-"
    ci_str <- "-"
    tstr   <- sprintf("F = %.2f", fval)
  } else {
    rel <- "Null"; eff <- "None"; se_str <- "-"; ci_str <- "-"; tstr <- "-"; pval <- NA_real_
  }
  
  data.frame(
    Response          = resp_label,
    Predictor         = pred_label,
    N                 = n_obs,
    Selected_model    = sel,
    Relationship      = rel,
    Estimate_or_edf   = eff,
    SE                = se_str,
    CI_95             = ci_str,
    Test_stat         = tstr,
    p_value           = ifelse(is.na(pval), "NA", ifelse(pval < 0.001, "<0.001", sprintf("%.4f", pval))),
    Adj_R2            = round(s$r.sq, 3),
    Dev_expl_pct      = round(s$dev.expl * 100, 1),
    AIC_ML            = aic_val,
    Delta_AIC_best    = dAIC_best,
    Delta_AIC_vs_null = dAIC_null,
    Akaike_weight     = wt_val,
    stringsAsFactors  = FALSE
  )
}

table1_gams <- do.call(rbind, lapply(rue_mods, summarize_gam_result))
rownames(table1_gams) <- NULL
cat("\n--- TABLE 1: FINAL GAM SUMMARY ---\n")
print(table1_gams, row.names = FALSE)
write.csv(table1_gams, tab_path("Table_1_GAM_Summary.csv"), row.names = FALSE)

# --- Figure 4: Raw observations separated from adjusted population-averaged GAM predictions ---
build_rue_annot <- function(mod_obj) {
  s    <- summary(mod_obj$final)
  sel  <- mod_obj$selected_model
  pred <- mod_obj$predictor
  
  if (sel %in% c("linear", "linear_rkm")) {
    est    <- s$p.table[pred, "Estimate"]
    se     <- s$p.table[pred, "Std. Error"]
    stat   <- s$p.table[pred, "t value"]
    pval   <- s$p.table[pred, "Pr(>|t|)"]
    p_expr <- if (pval < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == %.4f", pval)
    paste0(
      "atop(beta == ", sprintf("%.4f", est), " %+-% ", sprintf("%.4f", se), ",",
      "list(italic(t) == ", sprintf("%.2f", stat), ", ", p_expr, "))"
    )
  } else if (sel %in% c("smooth", "smooth_rkm")) {
    srow   <- paste0("s(", pred, ")")
    edf    <- s$s.table[srow, "edf"]
    fval   <- s$s.table[srow, "F"]
    pval   <- s$s.table[srow, "p-value"]
    p_expr <- if (pval < 0.001) "italic(P) < 0.001" else sprintf("italic(P) == %.4f", pval)
    paste0(
      "atop(list(edf == ", sprintf("%.2f", edf), ", italic(F) == ", sprintf("%.2f", fval), "),",
      p_expr, ")"
    )
  } else {
    "'Null model selected'"
  }
}

make_rue_panel <- function(mod_obj, xlab, ylab, panel_letter) {
  pred      <- make_adj_pred(mod_obj$final, mod_obj$data, mod_obj$predictor)
  annot_str <- build_rue_annot(mod_obj)
  
  ggplot() +
    geom_point(
      data = mod_obj$data,
      aes(x = .data[[mod_obj$predictor]], y = .data[[mod_obj$response]], colour = year_f),
      shape = 16, size = 1.35, alpha = 0.32
    ) +
    geom_rug(
      data = mod_obj$data,
      aes(x = .data[[mod_obj$predictor]]),
      sides = "b", colour = "grey30", alpha = 0.18,
      length = unit(0.022, "npc"), inherit.aes = FALSE
    ) +
    geom_ribbon(
      data = pred,
      aes(x = x, ymin = lower, ymax = upper),
      fill = "grey35", alpha = 0.28, colour = NA, show.legend = FALSE
    ) +
    geom_line(
      data = pred,
      aes(x = x, y = fit),
      colour = "black", linewidth = 1.05, show.legend = FALSE
    ) +
    scale_colour_manual(name = "observed samples", values = pal_year) +
    guides(colour = guide_legend(override.aes = list(alpha = 0.9, size = 2.2))) +
    annotate("text", x = Inf, y = Inf, label = annot_str, parse = TRUE,
             hjust = 1.05, vjust = 1.30, size = 3.05) +
    labs(x = xlab, y = ylab, title = panel_letter) +
    theme_pub
}

fig_rue <- (
  make_rue_panel(rue_mods$tp_S,    "taxonomic richness (S)",  expression(ln(RUE[TP])), "A") |
    make_rue_panel(rue_mods$tn_S,    "taxonomic richness (S)",  expression(ln(RUE[TN])), "B")
) / (
  make_rue_panel(rue_mods$tp_d_bp, "community dominance (d)", expression(ln(RUE[TP])), "C") |
    make_rue_panel(rue_mods$tn_d_bp, "community dominance (d)", expression(ln(RUE[TN])), "D")
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(fig_path("Figure_4_BEF_GAMs.pdf"),  plot = fig_rue, width = 190, height = 170, units = "mm", bg = "white")
ggsave(fig_path("Figure_4_BEF_GAMs.tiff"), plot = fig_rue, width = 190, height = 170, units = "mm", dpi = 600, compression = "lzw", bg = "white")
ggsave(fig_path("Figure_4_BEF_GAMs.png"),  plot = fig_rue, width = 190, height = 170, units = "mm", dpi = 600, bg = "white")

# --- 5B. Full GAM terms, variance components, concurvity & k-sensitivity (Tables S1-S3, Fig S1) ---
get_smooth_k_max <- function(sm) {
  if (!is.null(sm$bs.dim)) {
    as.numeric(sm$bs.dim)
  } else if (!is.null(sm$margin)) {
    prod(vapply(sm$margin, function(mg) as.numeric(mg$bs.dim), numeric(1)))
  } else {
    as.numeric(sm$last.para - sm$first.para + 1)
  }
}

format_smooth_basis <- function(sm) {
  cls <- class(sm)[1]
  dplyr::case_when(
    cls == "tprs.smooth"   ~ "tp (thin-plate spline)",
    cls == "random.effect" ~ "re (i.i.d. random effect)",
    cls == "tensor.smooth" ~ "ti (tensor-product re)",
    TRUE                   ~ cls
  )
}

# Table S2: Candidate ML AIC & Akaike weights
table_s2_aic <- do.call(rbind, lapply(names(rue_mods), function(nm) {
  obj <- rue_mods[[nm]]
  obj$AIC %>%
    dplyr::mutate(
      Response  = ifelse(obj$response == "ln_rue_tp", "ln(RUE_TP)", "ln(RUE_TN)"),
      Predictor = obj$predictor,
      Selected  = ifelse(model == obj$selected_model, "Yes", ""),
      df        = round(df, 2),
      AIC       = round(AIC, 2),
      delta_AIC = round(delta_AIC, 2),
      weight    = round(weight, 3)
    ) %>%
    dplyr::select(Response, Predictor, model, df, AIC, delta_AIC, weight, Selected)
}))
cat("\n--- TABLE S2: CANDIDATE GAM ML AIC & AKAIKE WEIGHTS ---\n")
print(table_s2_aic, row.names = FALSE)
write.csv(table_s2_aic, tab_path("Table_S2_GAM_AIC_Selection.csv"), row.names = FALSE)

# Table S1a: Complete term-by-term specification (final REML GAMs)
extract_full_gam_terms <- function(nm, obj) {
  m   <- obj$final
  s   <- summary(m)
  rsp <- ifelse(obj$response == "ln_rue_tp", "ln(RUE_TP)", "ln(RUE_TN)")
  
  p_df <- as.data.frame(s$p.table) %>%
    tibble::rownames_to_column("Term") %>%
    dplyr::transmute(
      Model_ID  = nm,
      Response  = rsp,
      Predictor = obj$predictor,
      Selected  = obj$selected_model,
      Component = "Parametric",
      Term      = Term,
      Basis     = "parametric",
      k_max     = NA_real_,
      edf       = 1.00,
      Ref_df    = 1.00,
      Estimate  = sprintf("%.4f +/- %.4f", Estimate, `Std. Error`),
      Stat      = sprintf("t = %.2f", `t value`),
      p_value   = ifelse(`Pr(>|t|)` < 0.001, "<0.001", sprintf("%.4f", `Pr(>|t|)`))
    )
  
  sm_labels <- vapply(m$smooth, function(sm) sm$label, character(1))
  k_max_vec <- stats::setNames(vapply(m$smooth, get_smooth_k_max, numeric(1)), sm_labels)
  basis_vec <- stats::setNames(vapply(m$smooth, format_smooth_basis, character(1)), sm_labels)
  
  s_df <- as.data.frame(s$s.table) %>%
    tibble::rownames_to_column("Term") %>%
    dplyr::transmute(
      Model_ID  = nm,
      Response  = rsp,
      Predictor = obj$predictor,
      Selected  = obj$selected_model,
      Component = ifelse(grepl("station|month_f", Term), "Random effect", "Smooth"),
      Term      = Term,
      Basis     = unname(basis_vec[Term]),
      k_max     = unname(k_max_vec[Term]),
      edf       = round(edf, 2),
      Ref_df    = round(Ref.df, 2),
      Estimate  = "smooth / RE",
      Stat      = sprintf("F = %.2f", F),
      p_value   = ifelse(`p-value` < 0.001, "<0.001", sprintf("%.4f", `p-value`))
    )
  
  dplyr::bind_rows(p_df, s_df)
}

gam_full_terms_tab <- do.call(rbind, lapply(names(rue_mods), function(nm) {
  extract_full_gam_terms(nm, rue_mods[[nm]])
}))
cat("\n--- TABLE S1a: COMPLETE TERM-BY-TERM SUMMARY OF FINAL REML GAMs ---\n")
print(gam_full_terms_tab, row.names = FALSE)
write.csv(gam_full_terms_tab, tab_path("Table_S1a_GAM_Full_Terms.csv"), row.names = FALSE)

# Table S1b: Random-effect & residual standard deviations via mgcv::gam.vcomp()
extract_vcomp_df <- function(nm, obj) {
  vc_raw <- suppressMessages(mgcv::gam.vcomp(obj$final, rescale = TRUE))
  vc_mat <- if (is.list(vc_raw) && !is.null(vc_raw$vc)) vc_raw$vc else as.matrix(vc_raw)
  
  as.data.frame(round(vc_mat, 4)) %>%
    tibble::rownames_to_column("Component") %>%
    dplyr::mutate(Model_ID = nm, Selected = obj$selected_model, .before = 1)
}

gam_vcomp_tab <- do.call(rbind, lapply(names(rue_mods), function(nm) {
  extract_vcomp_df(nm, rue_mods[[nm]])
}))
cat("\n--- TABLE S1b: RANDOM-EFFECT & RESIDUAL STANDARD DEVIATIONS ---\n")
print(gam_vcomp_tab, row.names = FALSE)
write.csv(gam_vcomp_tab, tab_path("Table_S1b_GAM_VarComp.csv"), row.names = FALSE)

# Table S1c: Concurvity comparison (selected model vs. + s(rkm, k = 6))
check_rkm_concurvity <- function(nm, obj) {
  dat_use <- obj$data
  m_sel   <- obj$final
  f_rkm   <- stats::update.formula(stats::formula(m_sel), . ~ . + s(rkm, k = 6, bs = "tp"))
  m_rkm   <- mgcv::gam(f_rkm, data = dat_use, method = "REML")
  
  extract_conc <- function(mod, label) {
    cm <- mgcv::concurvity(mod, full = TRUE)
    tibble::tibble(
      Model_ID = nm,
      Spec     = label,
      Term     = colnames(cm),
      Worst    = round(as.numeric(cm["worst", ]), 3),
      Observed = round(as.numeric(cm["observed", ]), 3),
      Estimate = round(as.numeric(cm["estimate", ]), 3)
    )
  }
  
  dplyr::bind_rows(
    extract_conc(m_sel, "Final selected (no rkm)"),
    extract_conc(m_rkm, "Alternative (+ s(rkm, k = 6))")
  )
}

gam_concurvity_tab <- do.call(rbind, lapply(names(rue_mods), function(nm) {
  check_rkm_concurvity(nm, rue_mods[[nm]])
}))
cat("\n--- TABLE S1c: CONCURVITY DIAGNOSTICS (FINAL MODEL vs. + s(rkm)) ---\n")
print(gam_concurvity_tab, row.names = FALSE)
write.csv(gam_concurvity_tab, tab_path("Table_S1c_GAM_Concurvity.csv"), row.names = FALSE)

# Table S3 & Figure S1: Basis-dimension (k) sensitivity across k in {4, 6, 8, 10, 12}
k_grid <- c(4L, 6L, 8L, 10L, 12L)

select_gam_at_k <- function(dat_use, resp, pred, kv) {
  base_rhs <- "section + s(station, bs = 're') + ti(month_f, year_f, bs = c('re', 're'))"
  f_list <- list(
    null       = stats::as.formula(paste0(resp, " ~ ", base_rhs)),
    linear     = stats::as.formula(paste0(resp, " ~ ", pred, " + ", base_rhs)),
    smooth     = stats::as.formula(paste0(resp, " ~ s(", pred, ", k = ", kv, ", bs = 'tp') + ", base_rhs)),
    null_rkm   = stats::as.formula(paste0(resp, " ~ s(rkm, k = ", kv, ", bs = 'tp') + ", base_rhs)),
    linear_rkm = stats::as.formula(paste0(resp, " ~ ", pred, " + s(rkm, k = ", kv, ", bs = 'tp') + ", base_rhs)),
    smooth_rkm = stats::as.formula(paste0(resp, " ~ s(", pred, ", k = ", kv, ", bs = 'tp') + s(rkm, k = ", kv, ", bs = 'tp') + ", base_rhs))
  )
  
  fits     <- lapply(f_list, function(f) mgcv::gam(f, data = dat_use, method = "ML"))
  aic_vals <- vapply(fits, stats::AIC, numeric(1))
  delta    <- aic_vals - min(aic_vals)
  
  parsimony_order <- c("null", "linear", "smooth", "null_rkm", "linear_rkm", "smooth_rkm")
  within2  <- names(delta)[delta < 2]
  selected <- parsimony_order[parsimony_order %in% within2][1]
  
  aic_rkm_name <- paste0(selected, "_rkm")
  delta_rkm <- if (aic_rkm_name %in% names(aic_vals)) {
    aic_vals[[aic_rkm_name]] - aic_vals[[selected]]
  } else {
    NA_real_
  }
  
  data.frame(
    k_basis        = kv,
    Best_AIC_model = names(which.min(aic_vals)),
    Selected_model = selected,
    Best_AIC       = round(min(aic_vals), 2),
    Delta_AIC_rkm  = round(delta_rkm, 2),
    stringsAsFactors = FALSE
  )
}

k_selection_check <- do.call(rbind, lapply(k_grid, function(kv) {
  do.call(rbind, lapply(names(rue_mods), function(nm) {
    obj <- rue_mods[[nm]]
    out <- select_gam_at_k(obj$data, obj$response, obj$predictor, kv)
    dplyr::mutate(out, Model_ID = nm, .before = 1)
  }))
}))
cat("\n--- k-SENSITIVITY PART 1: ML MODEL SELECTION INVARIANCE ---\n")
print(k_selection_check, row.names = FALSE)

predict_pop_curve <- function(mod, dat_use, pred, n = 200) {
  x_seq <- seq(min(dat_use[[pred]], na.rm = TRUE),
               max(dat_use[[pred]], na.rm = TRUE),
               length.out = n)
  nd <- data.frame(
    x_tmp   = x_seq,
    section = factor(levels(dat_use$section)[1], levels = levels(dat_use$section)),
    station = factor(levels(dat_use$station)[1], levels = levels(dat_use$station)),
    month_f = factor(levels(dat_use$month_f)[1], levels = levels(dat_use$month_f)),
    year_f  = factor(levels(dat_use$year_f)[1],  levels = levels(dat_use$year_f))
  )
  names(nd)[1]  <- pred
  sm_labels     <- vapply(mod$smooth, function(sm) sm$label, character(1))
  exclude_terms <- sm_labels[grepl("station|month_f", sm_labels)]
  
  pr <- stats::predict(mod, newdata = nd, se.fit = TRUE,
                       exclude = exclude_terms, newdata.guaranteed = TRUE)
  data.frame(
    x     = x_seq,
    fit   = as.numeric(pr$fit),
    lower = as.numeric(pr$fit - 1.96 * pr$se.fit),
    upper = as.numeric(pr$fit + 1.96 * pr$se.fit)
  )
}

run_k_smooth_sensitivity <- function(nm, obj, k_vals = k_grid) {
  dat_use <- obj$data
  resp    <- obj$response
  pred    <- obj$predictor
  srow    <- paste0("s(", pred, ")")
  
  mods <- stats::setNames(lapply(k_vals, function(kv) {
    form <- stats::as.formula(paste0(
      resp, " ~ s(", pred, ", k = ", kv, ", bs = 'tp') + ",
      "section + s(station, bs = 're') + ti(month_f, year_f, bs = c('re', 're'))"
    ))
    mgcv::gam(form, data = dat_use, method = "REML")
  }), paste0("k", k_vals))
  
  preds   <- lapply(mods, function(m) predict_pop_curve(m, dat_use, pred, n = 200))
  ref_fit <- preds[["k6"]]$fit
  
  summary_rows <- do.call(rbind, lapply(seq_along(k_vals), function(i) {
    kv <- k_vals[i]
    m  <- mods[[i]]
    s  <- summary(m)
    set.seed(123)
    kc <- mgcv::k.check(m)
    pr <- preds[[i]]$fit
    
    data.frame(
      Model_ID     = nm,
      Response     = ifelse(resp == "ln_rue_tp", "ln(RUE_TP)", "ln(RUE_TN)"),
      Predictor    = pred,
      k_basis      = kv,
      k_prime      = if (srow %in% rownames(kc)) round(kc[srow, "k'"], 0) else NA_real_,
      edf          = round(s$s.table[srow, "edf"], 2),
      F_stat       = round(s$s.table[srow, "F"], 2),
      p_smooth     = ifelse(s$s.table[srow, "p-value"] < 0.001, "<0.001",
                            sprintf("%.4f", s$s.table[srow, "p-value"])),
      k_index      = if (srow %in% rownames(kc)) round(kc[srow, "k-index"], 3) else NA_real_,
      k_check_p    = if (srow %in% rownames(kc)) round(kc[srow, "p-value"], 3) else NA_real_,
      Adj_R2       = round(s$r.sq, 3),
      Dev_expl_pct = round(s$dev.expl * 100, 1),
      r_vs_k6      = round(stats::cor(pr, ref_fit), 4),
      max_diff_k6  = round(max(abs(pr - ref_fit)), 4),
      stringsAsFactors = FALSE
    )
  }))
  
  pred_df <- do.call(rbind, lapply(seq_along(k_vals), function(i) {
    preds[[i]] %>%
      dplyr::mutate(
        Model_ID  = nm,
        Response  = ifelse(resp == "ln_rue_tp", "ln(RUE_TP)", "ln(RUE_TN)"),
        Predictor = pred,
        k_basis   = factor(paste0("k = ", k_vals[i]), levels = paste0("k = ", k_vals))
      )
  }))
  
  list(summary = summary_rows, preds = pred_df)
}

k_sens_list  <- lapply(names(rue_mods), function(nm) run_k_smooth_sensitivity(nm, rue_mods[[nm]]))
k_sens_table <- do.call(rbind, lapply(k_sens_list, `[[`, "summary"))
k_sens_preds <- do.call(rbind, lapply(k_sens_list, `[[`, "preds"))

cat("\n--- TABLE S3: SMOOTH ESTIMATES, k.check() & CURVE SIMILARITY ACROSS k ---\n")
print(k_sens_table, row.names = FALSE)
write.csv(k_sens_table, tab_path("Table_S3_GAM_k_Sensitivity.csv"), row.names = FALSE)

okabe_ito_k <- c(
  "k = 4"  = "#E69F00",
  "k = 6"  = "#000000",
  "k = 8"  = "#0072B2",
  "k = 10" = "#009E73",
  "k = 12" = "#CC79A7"
)

plot_k_panel <- function(model_id, xlab, ylab, tag_lbl) {
  sub_pred <- dplyr::filter(k_sens_preds, Model_ID == model_id)
  sub_ref  <- dplyr::filter(sub_pred, k_basis == "k = 6")
  
  ggplot(sub_pred, aes(x = x, y = fit, colour = k_basis, linetype = k_basis)) +
    geom_ribbon(
      data = sub_ref,
      aes(x = x, ymin = lower, ymax = upper),
      inherit.aes = FALSE, fill = "grey75", alpha = 0.4
    ) +
    geom_line(linewidth = 0.9) +
    scale_colour_manual(name = "Basis dimension", values = okabe_ito_k) +
    scale_linetype_manual(
      name = "Basis dimension",
      values = c("k = 4" = "dotted", "k = 6" = "solid", "k = 8" = "dashed",
                 "k = 10" = "dotdash", "k = 12" = "longdash")
    ) +
    labs(x = xlab, y = ylab, title = tag_lbl) +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 12))
}

fig_s1 <- (
  plot_k_panel("tp_S",    "Taxonomic richness (S)",      expression(ln(RUE[TP])), "A") |
    plot_k_panel("tn_S",    "Taxonomic richness (S)",      expression(ln(RUE[TN])), "B")
) / (
  plot_k_panel("tp_d_bp", "Berger-Parker dominance (d)", expression(ln(RUE[TP])), "C") |
    plot_k_panel("tn_d_bp", "Berger-Parker dominance (d)", expression(ln(RUE[TN])), "D")
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(fig_path("Figure_S1_GAM_k_Sensitivity.png"),
       plot = fig_s1, width = 180, height = 150, units = "mm", dpi = 600, bg = "white")

# ------------------------------------------------------------------------------
# 6. JOINT (S + d) GAM COMPARISON, EFFECT SIZES & FIGURE S4 (TABLE S9)
# ------------------------------------------------------------------------------
dat_joint <- r_mod %>%
  dplyr::filter(
    is.finite(ln_rue_tp), is.finite(ln_rue_tn),
    is.finite(S), is.finite(d_bp),
    !is.na(section), !is.na(station), !is.na(month_f), !is.na(year_f)
  ) %>%
  dplyr::mutate(
    S_z         = as.numeric(scale(S)),
    d_z         = as.numeric(scale(d_bp)),
    ln_rue_tp_z = as.numeric(scale(ln_rue_tp)),
    ln_rue_tn_z = as.numeric(scale(ln_rue_tn))
  )

cat(sprintf("\n--- S vs. d COLLINEARITY CHECK (N = %d) ---\n", nrow(dat_joint)))
cor_pear <- stats::cor.test(dat_joint$S, dat_joint$d_bp, method = "pearson")
cor_spea <- stats::cor.test(dat_joint$S, dat_joint$d_bp, method = "spearman", exact = FALSE)
cat(sprintf("Pearson r(S, d_bp) = %.4f (p = %.4g) | Simple VIF = %.3f\n",
            cor_pear$estimate, cor_pear$p.value, 1 / (1 - cor_pear$estimate^2)))
cat(sprintf("Spearman rho(S, d) = %.4f (p = %.4g)\n",
            cor_spea$estimate, cor_spea$p.value))

compute_quantile_span <- function(mod, dat_use, pred, q_lo = 0.25, q_hi = 0.75, y_sd = 1) {
  vals <- as.numeric(stats::quantile(dat_use[[pred]], probs = c(q_lo, q_hi), na.rm = TRUE))
  nd <- data.frame(
    S       = rep(stats::median(dat_use$S, na.rm = TRUE), 2),
    d_bp    = rep(stats::median(dat_use$d_bp, na.rm = TRUE), 2),
    section = factor(rep(levels(dat_use$section)[1], 2), levels = levels(dat_use$section)),
    station = factor(rep(levels(dat_use$station)[1], 2), levels = levels(dat_use$station)),
    month_f = factor(rep(levels(dat_use$month_f)[1], 2), levels = levels(dat_use$month_f)),
    year_f  = factor(rep(levels(dat_use$year_f)[1],  2), levels = levels(dat_use$year_f))
  )
  nd[[pred]] <- vals
  
  Xp       <- stats::predict(mod, newdata = nd, type = "lpmatrix")
  cvec     <- as.numeric(Xp[2, ] - Xp[1, ])
  Vb       <- stats::vcov(mod)
  diff_est <- sum(cvec * stats::coef(mod))
  diff_se  <- sqrt(as.numeric(t(cvec) %*% Vb %*% cvec))
  
  list(
    x_lo = vals[1], x_hi = vals[2],
    est = diff_est, se = diff_se,
    lwr = diff_est - 1.96 * diff_se, upr = diff_est + 1.96 * diff_se,
    est_sd = diff_est / y_sd,
    lwr_sd = (diff_est - 1.96 * diff_se) / y_sd,
    upr_sd = (diff_est + 1.96 * diff_se) / y_sd
  )
}

compute_partial_sd_ratio <- function(mod, term_name, y_sd) {
  tm <- stats::predict(mod, type = "terms")
  if (!term_name %in% colnames(tm)) return(NA_real_)
  stats::sd(tm[, term_name]) / y_sd
}

run_joint_gam_suite <- function(dat_use, resp_col, resp_label) {
  base_rhs <- "section + s(station, bs = 're') + ti(month_f, year_f, bs = c('re', 're'))"
  y_sd     <- stats::sd(dat_use[[resp_col]])
  
  specs <- list(
    M0_null        = paste0(resp_col, " ~ ", base_rhs),
    M1_linear_S    = paste0(resp_col, " ~ S + ", base_rhs),
    M2_linear_d    = paste0(resp_col, " ~ d_bp + ", base_rhs),
    M3_smooth_S    = paste0(resp_col, " ~ s(S, k = 6, bs = 'tp') + ", base_rhs),
    M4_smooth_d    = paste0(resp_col, " ~ s(d_bp, k = 6, bs = 'tp') + ", base_rhs),
    M5_joint_lin   = paste0(resp_col, " ~ S + d_bp + ", base_rhs),
    M6_joint_S_sd  = paste0(resp_col, " ~ S + s(d_bp, k = 6, bs = 'tp') + ", base_rhs),
    M7_joint_sS_sd = paste0(resp_col, " ~ s(S, k = 6, bs = 'tp') + s(d_bp, k = 6, bs = 'tp') + ", base_rhs),
    M8_joint_inter = paste0(resp_col, " ~ s(S, k = 6, bs = 'tp') + s(d_bp, k = 6, bs = 'tp') + ti(S, d_bp, k = c(4, 4)) + ", base_rhs)
  )
  
  fits_ml   <- lapply(specs, function(f) mgcv::gam(stats::as.formula(f), data = dat_use, method = "ML"))
  fits_reml <- lapply(specs, function(f) mgcv::gam(stats::as.formula(f), data = dat_use, method = "REML"))
  
  s0_reml <- summary(fits_reml$M0_null)
  dev0_ml <- stats::deviance(fits_ml$M0_null)
  
  comp_tab <- do.call(rbind, lapply(names(specs), function(mn) {
    m_ml   <- fits_ml[[mn]]
    m_reml <- fits_reml[[mn]]
    sr     <- summary(m_reml)
    data.frame(
      Response         = resp_label,
      Model            = mn,
      df_ML            = round(as.numeric(attr(stats::logLik(m_ml), "df")), 2),
      logLik_ML        = round(as.numeric(stats::logLik(m_ml)), 2),
      AIC_ML           = round(stats::AIC(m_ml), 2),
      Adj_R2_REML      = round(sr$r.sq, 3),
      Delta_R2_vs_Null = round(sr$r.sq - s0_reml$r.sq, 3),
      Dev_expl_pct     = round(sr$dev.expl * 100, 2),
      Delta_Dev_vs_M0  = round((sr$dev.expl - s0_reml$dev.expl) * 100, 2),
      Partial_R2_devML = round((dev0_ml - stats::deviance(m_ml)) / dev0_ml * 100, 2),
      stringsAsFactors = FALSE
    )
  }))
  
  comp_tab$Delta_AIC <- round(comp_tab$AIC_ML - min(comp_tab$AIC_ML), 2)
  comp_tab$Weight    <- round(exp(-0.5 * comp_tab$Delta_AIC) / sum(exp(-0.5 * comp_tab$Delta_AIC)), 3)
  comp_tab <- comp_tab %>%
    dplyr::arrange(AIC_ML) %>%
    dplyr::select(Response, Model, df_ML, logLik_ML, AIC_ML, Delta_AIC, Weight,
                  Adj_R2_REML, Delta_R2_vs_Null, Dev_expl_pct, Delta_Dev_vs_M0, Partial_R2_devML)
  
  extract_focal_terms <- function(m, label) {
    sr   <- summary(m)
    rows <- list()
    for (pterm in c("S", "d_bp")) {
      if (pterm %in% rownames(sr$p.table)) {
        rows[[length(rows) + 1]] <- data.frame(
          Response = resp_label, Model = label, Term = pterm, Type = "Linear",
          Estimate_or_edf = sprintf("beta = %.4f +/- %.4f", sr$p.table[pterm, "Estimate"], sr$p.table[pterm, "Std. Error"]),
          Stat    = sprintf("t = %.2f", sr$p.table[pterm, "t value"]),
          p_value = ifelse(sr$p.table[pterm, "Pr(>|t|)"] < 0.001, "<0.001", sprintf("%.4f", sr$p.table[pterm, "Pr(>|t|)"])),
          stringsAsFactors = FALSE
        )
      }
    }
    for (sterm in c("s(S)", "s(d_bp)", "ti(S,d_bp)")) {
      if (sterm %in% rownames(sr$s.table)) {
        rows[[length(rows) + 1]] <- data.frame(
          Response = resp_label, Model = label, Term = sterm, Type = "Smooth",
          Estimate_or_edf = sprintf("edf = %.2f (Ref.df = %.2f)", sr$s.table[sterm, "edf"], sr$s.table[sterm, "Ref.df"]),
          Stat    = sprintf("F = %.2f", sr$s.table[sterm, "F"]),
          p_value = ifelse(sr$s.table[sterm, "p-value"] < 0.001, "<0.001", sprintf("%.4f", sr$s.table[sterm, "p-value"])),
          stringsAsFactors = FALSE
        )
      }
    }
    do.call(rbind, rows)
  }
  
  joint_terms <- dplyr::bind_rows(
    extract_focal_terms(fits_reml$M1_linear_S,    "M1: S (single)"),
    extract_focal_terms(fits_reml$M2_linear_d,    "M2: d (single linear)"),
    extract_focal_terms(fits_reml$M4_smooth_d,    "M4: s(d) (single smooth)"),
    extract_focal_terms(fits_reml$M5_joint_lin,   "M5: S + d (joint linear)"),
    extract_focal_terms(fits_reml$M6_joint_S_sd,  "M6: S + s(d) (joint best-form)"),
    extract_focal_terms(fits_reml$M7_joint_sS_sd, "M7: s(S) + s(d) (joint smooth)"),
    extract_focal_terms(fits_reml$M8_joint_inter, "M8: s(S) + s(d) + ti(S,d)")
  )
  
  conc_m7  <- mgcv::concurvity(fits_reml$M7_joint_sS_sd, full = FALSE)$observed
  conc_S_d <- if ("s(S)" %in% rownames(conc_m7) && "s(d_bp)" %in% colnames(conc_m7)) {
    round(conc_m7["s(S)", "s(d_bp)"], 3)
  } else NA_real_
  
  resp_z <- paste0(resp_col, "_z")
  m1_z <- mgcv::gam(stats::as.formula(paste0(resp_z, " ~ S_z + ", base_rhs)), data = dat_use, method = "REML")
  m2_z <- mgcv::gam(stats::as.formula(paste0(resp_z, " ~ d_z + ", base_rhs)), data = dat_use, method = "REML")
  m5_z <- mgcv::gam(stats::as.formula(paste0(resp_z, " ~ S_z + d_z + ", base_rhs)), data = dat_use, method = "REML")
  
  get_z_row <- function(mod, label, term_z) {
    pt  <- summary(mod)$p.table
    est <- pt[term_z, "Estimate"]
    se  <- pt[term_z, "Std. Error"]
    data.frame(
      Response = resp_label, Model = label, Predictor = term_z,
      Beta_std = round(est, 3), SE_std = round(se, 3),
      CI95_lo  = round(est - 1.96 * se, 3),
      CI95_hi  = round(est + 1.96 * se, 3),
      t_val    = round(pt[term_z, "t value"], 2),
      p_val    = ifelse(pt[term_z, "Pr(>|t|)"] < 0.001, "<0.001", sprintf("%.4f", pt[term_z, "Pr(>|t|)"])),
      stringsAsFactors = FALSE
    )
  }
  
  std_lin_tab <- dplyr::bind_rows(
    get_z_row(m1_z, "M1: Single linear S",  "S_z"),
    get_z_row(m2_z, "M2: Single linear d",  "d_z"),
    get_z_row(m5_z, "M5: Joint linear S+d", "S_z"),
    get_z_row(m5_z, "M5: Joint linear S+d", "d_z")
  )
  
  dev_m0     <- summary(fits_reml$M0_null)$dev.expl * 100
  dev_S      <- summary(fits_reml$M1_linear_S)$dev.expl * 100 - dev_m0
  dev_d      <- summary(fits_reml$M4_smooth_d)$dev.expl * 100 - dev_m0
  dev_jt     <- summary(fits_reml$M6_joint_S_sd)$dev.expl * 100 - dev_m0
  uniq_S     <- dev_jt - dev_d
  uniq_d     <- dev_jt - dev_S
  shared_S_d <- dev_S + dev_d - dev_jt
  
  dAIC_drop_S <- stats::AIC(fits_ml$M4_smooth_d) - stats::AIC(fits_ml$M6_joint_S_sd)
  dAIC_drop_d <- stats::AIC(fits_ml$M1_linear_S) - stats::AIC(fits_ml$M6_joint_S_sd)
  
  build_eff_row <- function(mod, label, pred, term_col, dAIC_drop = NA_real_, uniq_dev = NA_real_) {
    sp_iqr <- compute_quantile_span(mod, dat_use, pred, 0.25, 0.75, y_sd = y_sd)
    sp_80  <- compute_quantile_span(mod, dat_use, pred, 0.10, 0.90, y_sd = y_sd)
    psd    <- compute_partial_sd_ratio(mod, term_col, y_sd = y_sd)
    data.frame(
      Response           = resp_label,
      Model              = label,
      Predictor          = pred,
      Partial_SD_ratio   = round(psd, 3),
      IQR_delta_lnRUE    = sprintf("%.3f (%.3f, %.3f)", sp_iqr$est, sp_iqr$lwr, sp_iqr$upr),
      IQR_delta_SDy      = sprintf("%.3f (%.3f, %.3f)", sp_iqr$est_sd, sp_iqr$lwr_sd, sp_iqr$upr_sd),
      P10_90_delta_lnRUE = sprintf("%.3f (%.3f, %.3f)", sp_80$est, sp_80$lwr, sp_80$upr),
      P10_90_delta_SDy   = sprintf("%.3f (%.3f, %.3f)", sp_80$est_sd, sp_80$lwr_sd, sp_80$upr_sd),
      Drop1_dAIC_ML      = round(dAIC_drop, 2),
      Unique_Dev_pct     = round(uniq_dev, 2),
      stringsAsFactors   = FALSE
    )
  }
  
  eff_tab <- dplyr::bind_rows(
    build_eff_row(fits_reml$M1_linear_S,   "Single (M1: S)",       "S",    "S",       NA_real_,    dev_S),
    build_eff_row(fits_reml$M4_smooth_d,   "Single (M4: s(d))",    "d_bp", "s(d_bp)", NA_real_,    dev_d),
    build_eff_row(fits_reml$M6_joint_S_sd, "Joint (M6: S + s(d))", "S",    "S",       dAIC_drop_S, uniq_S),
    build_eff_row(fits_reml$M6_joint_S_sd, "Joint (M6: S + s(d))", "d_bp", "s(d_bp)", dAIC_drop_d, uniq_d)
  )
  
  varpart_row <- data.frame(
    Response         = resp_label,
    Null_Dev_pct     = round(dev_m0, 2),
    Marg_S_pct       = round(dev_S, 2),
    Marg_d_pct       = round(dev_d, 2),
    Joint_Sd_pct     = round(dev_jt, 2),
    Unique_S_pct     = round(uniq_S, 2),
    Unique_d_pct     = round(uniq_d, 2),
    Shared_Sd_pct    = round(shared_S_d, 2),
    Pairwise_Conc_M7 = conc_S_d,
    stringsAsFactors = FALSE
  )
  
  list(comp_tab = comp_tab, joint_terms = joint_terms, std_lin_tab = std_lin_tab,
       eff_tab = eff_tab, varpart_row = varpart_row, fits_reml = fits_reml)
}

joint_tp <- run_joint_gam_suite(dat_joint, "ln_rue_tp", "ln(RUE_TP)")
joint_tn <- run_joint_gam_suite(dat_joint, "ln_rue_tn", "ln(RUE_TN)")

tab_s9_comp    <- dplyr::bind_rows(joint_tp$comp_tab,    joint_tn$comp_tab)
tab_s9_terms   <- dplyr::bind_rows(joint_tp$joint_terms, joint_tn$joint_terms)
tab_s9_stdlin  <- dplyr::bind_rows(joint_tp$std_lin_tab, joint_tn$std_lin_tab)
tab_s9_eff     <- dplyr::bind_rows(joint_tp$eff_tab,     joint_tn$eff_tab)
tab_s9_varpart <- dplyr::bind_rows(joint_tp$varpart_row, joint_tn$varpart_row)

cat("\n--- TABLE S9a: 9-MODEL ML AIC COMPARISON ---\n")
print(tab_s9_comp, row.names = FALSE)
cat("\n--- TABLE S9b: SINGLE vs. JOINT REML FOCAL TERMS ---\n")
print(tab_s9_terms, row.names = FALSE)
cat("\n--- TABLE S9c: STANDARDISED LINEAR SLOPES ---\n")
print(tab_s9_stdlin, row.names = FALSE)
cat("\n--- TABLE S9d: COMPARABLE EFFECT SIZES ---\n")
print(tab_s9_eff, row.names = FALSE)
cat("\n--- TABLE S9e: DEVIANCE PARTITIONING ABOVE NULL MODEL ---\n")
print(tab_s9_varpart, row.names = FALSE)

write.csv(tab_s9_comp,    tab_path("Table_S9a_Joint_Model_Comparison.csv"),  row.names = FALSE)
write.csv(tab_s9_terms,   tab_path("Table_S9b_Joint_Model_Terms.csv"),       row.names = FALSE)
write.csv(tab_s9_stdlin,  tab_path("Table_S9c_Std_Linear_Slopes.csv"),       row.names = FALSE)
write.csv(tab_s9_eff,     tab_path("Table_S9d_Effect_Sizes.csv"),            row.names = FALSE)
write.csv(tab_s9_varpart, tab_path("Table_S9e_Deviance_Partitioning.csv"),   row.names = FALSE)

# --- Figure S4: Single-predictor vs. Joint (S + s(d)) adjusted curves ---
make_joint_curve <- function(mod, dat_use, pred, spec_label, n = 200) {
  x_seq <- seq(min(dat_use[[pred]]), max(dat_use[[pred]]), length.out = n)
  nd <- data.frame(
    S       = rep(stats::median(dat_use$S), n),
    d_bp    = rep(stats::median(dat_use$d_bp), n),
    section = factor(rep(levels(dat_use$section)[1], n), levels = levels(dat_use$section)),
    station = factor(rep(levels(dat_use$station)[1], n), levels = levels(dat_use$station)),
    month_f = factor(rep(levels(dat_use$month_f)[1], n), levels = levels(dat_use$month_f)),
    year_f  = factor(rep(levels(dat_use$year_f)[1],  n), levels = levels(dat_use$year_f))
  )
  nd[[pred]]    <- x_seq
  sm_labels     <- vapply(mod$smooth, function(sm) sm$label, character(1))
  exclude_terms <- sm_labels[grepl("station|month_f", sm_labels)]
  
  pr <- stats::predict(mod, newdata = nd, se.fit = TRUE,
                       exclude = exclude_terms, newdata.guaranteed = TRUE)
  data.frame(
    x    = x_seq,
    fit  = as.numeric(pr$fit),
    lwr  = as.numeric(pr$fit - 1.96 * pr$se.fit),
    upr  = as.numeric(pr$fit + 1.96 * pr$se.fit),
    Spec = spec_label,
    stringsAsFactors = FALSE
  )
}

plot_joint_panel <- function(res_obj, pred, m_single_name, xlab, ylab, tag_lbl) {
  df_plot <- dplyr::bind_rows(
    make_joint_curve(res_obj$fits_reml[[m_single_name]], dat_joint, pred, "Single-predictor GAM"),
    make_joint_curve(res_obj$fits_reml$M6_joint_S_sd,    dat_joint, pred, "Joint GAM: S + s(d)")
  ) %>%
    dplyr::mutate(Spec = factor(Spec, levels = c("Single-predictor GAM", "Joint GAM: S + s(d)")))
  
  ggplot(df_plot, aes(x = x, y = fit, colour = Spec, fill = Spec, linetype = Spec)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.22, colour = NA) +
    geom_line(linewidth = 1.0) +
    scale_colour_manual(name = NULL, values = c("#0072B2", "#D55E00")) +
    scale_fill_manual(name = NULL,   values = c("#0072B2", "#D55E00")) +
    scale_linetype_manual(name = NULL, values = c("solid", "dashed")) +
    labs(x = xlab, y = ylab, title = tag_lbl) +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 12))
}

fig_s4 <- (
  plot_joint_panel(joint_tp, "S",    "M1_linear_S", "Taxonomic richness (S)",      expression(ln(RUE[TP])), "A") |
    plot_joint_panel(joint_tn, "S",    "M1_linear_S", "Taxonomic richness (S)",      expression(ln(RUE[TN])), "B")
) / (
  plot_joint_panel(joint_tp, "d_bp", "M4_smooth_d", "Berger-Parker dominance (d)", expression(ln(RUE[TP])), "C") |
    plot_joint_panel(joint_tn, "d_bp", "M4_smooth_d", "Berger-Parker dominance (d)", expression(ln(RUE[TN])), "D")
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(fig_path("Figure_S4_Joint_GAM_Effects.png"),
       plot = fig_s4, width = 180, height = 150, units = "mm", dpi = 600, bg = "white")

# ------------------------------------------------------------------------------
# 7. DOMINANCE-RUE CURVE SHAPE, DERIVATIVES, THRESHOLDS & FIGURE S5 (TABLE S10)
# ------------------------------------------------------------------------------
dat_shape <- r_mod %>%
  dplyr::filter(
    is.finite(ln_rue_tp), is.finite(ln_rue_tn),
    is.finite(d_bp), d_bp > 0,
    !is.na(section), !is.na(station), !is.na(month_f), !is.na(year_f)
  ) %>%
  dplyr::mutate(
    year_o    = ordered(year_f,  levels = levels(year_f)),
    section_o = ordered(section, levels = c("upper", "middle", "lower"))
  )

compute_smooth_derivative <- function(mod, dat_use, n_grid = 200, eps = 1e-5, n_sim = 10000) {
  d_seq <- seq(min(dat_use$d_bp) + eps, max(dat_use$d_bp) - eps, length.out = n_grid)
  
  make_nd <- function(d_vals) {
    data.frame(
      d_bp    = d_vals,
      section = factor(rep(levels(dat_use$section)[1], length(d_vals)), levels = levels(dat_use$section)),
      station = factor(rep(levels(dat_use$station)[1], length(d_vals)), levels = levels(dat_use$station)),
      month_f = factor(rep(levels(dat_use$month_f)[1], length(d_vals)), levels = levels(dat_use$month_f)),
      year_f  = factor(rep(levels(dat_use$year_f)[1],  length(d_vals)), levels = levels(dat_use$year_f))
    )
  }
  
  nd0 <- make_nd(d_seq)
  ndp <- make_nd(d_seq + eps)
  ndm <- make_nd(d_seq - eps)
  
  sm_labels     <- vapply(mod$smooth, function(sm) sm$label, character(1))
  exclude_terms <- sm_labels[grepl("station|month_f", sm_labels)]
  pr <- stats::predict(mod, newdata = nd0, se.fit = TRUE,
                       exclude = exclude_terms, newdata.guaranteed = TRUE)
  
  Xp_p <- stats::predict(mod, newdata = ndp, type = "lpmatrix")
  Xp_m <- stats::predict(mod, newdata = ndm, type = "lpmatrix")
  Xd   <- (Xp_p - Xp_m) / (2 * eps)
  
  beta     <- stats::coef(mod)
  Vb       <- stats::vcov(mod)
  deriv    <- as.numeric(Xd %*% beta)
  se_deriv <- sqrt(pmax(rowSums((Xd %*% Vb) * Xd), 0))
  
  # Simultaneous 95% CI via posterior simulation (Simpson 2018)
  set.seed(123)
  B_sim    <- rmvn_safe(n_sim, rep(0, ncol(Vb)), Vb)
  D_sim    <- Xd %*% t(B_sim)
  ok_se    <- se_deriv > 1e-12
  abs_t    <- abs(D_sim[ok_se, , drop = FALSE]) / se_deriv[ok_se]
  crit_sim <- as.numeric(stats::quantile(apply(abs_t, 2, max), probs = 0.95, type = 8))
  
  data.frame(
    d_bp          = d_seq,
    fit           = as.numeric(pr$fit),
    fit_lwr       = as.numeric(pr$fit - 1.96 * pr$se.fit),
    fit_upr       = as.numeric(pr$fit + 1.96 * pr$se.fit),
    deriv         = deriv,
    deriv_se      = se_deriv,
    deriv_pw_lwr  = deriv - 1.96 * se_deriv,
    deriv_pw_upr  = deriv + 1.96 * se_deriv,
    deriv_sim_lwr = deriv - crit_sim * se_deriv,
    deriv_sim_upr = deriv + crit_sim * se_deriv,
    sig_pos_pw    = (deriv - 1.96 * se_deriv) > 0,
    sig_neg_pw    = (deriv + 1.96 * se_deriv) < 0,
    sig_pos_sim   = (deriv - crit_sim * se_deriv) > 0,
    sig_neg_sim   = (deriv + crit_sim * se_deriv) < 0,
    crit_sim      = crit_sim
  )
}

run_shape_consistency_suite <- function(dat_use, resp_col, resp_label) {
  base_rhs <- "section + s(station, bs = 're') + ti(month_f, year_f, bs = c('re', 're'))"
  
  # A. Global GAM + first-derivative regimes
  f_global   <- stats::as.formula(paste0(resp_col, " ~ s(d_bp, k = 6, bs = 'tp') + ", base_rhs))
  m_gam_ml   <- mgcv::gam(f_global, data = dat_use, method = "ML")
  m_gam_reml <- mgcv::gam(f_global, data = dat_use, method = "REML")
  
  deriv_df <- compute_smooth_derivative(m_gam_reml, dat_use) %>%
    dplyr::mutate(Response = resp_label, .before = 1)
  
  idx_max_slope <- which.max(deriv_df$deriv)
  idx_peak_fit  <- which.max(deriv_df$fit)
  pos_pw_d      <- deriv_df$d_bp[deriv_df$sig_pos_pw]
  pos_sim_d     <- deriv_df$d_bp[deriv_df$sig_pos_sim]
  neg_pw_d      <- deriv_df$d_bp[deriv_df$sig_neg_pw]
  neg_sim_d     <- deriv_df$d_bp[deriv_df$sig_neg_sim]
  
  after_peak_slope <- deriv_df[idx_max_slope:nrow(deriv_df), ]
  zero_cross_idx   <- which(diff(sign(after_peak_slope$deriv)) < 0)
  d_zero_deriv     <- if (length(zero_cross_idx) > 0) {
    i0 <- zero_cross_idx[1]
    d1 <- after_peak_slope$d_bp[i0];  d2 <- after_peak_slope$d_bp[i0 + 1]
    y1 <- after_peak_slope$deriv[i0]; y2 <- after_peak_slope$deriv[i0 + 1]
    d1 - y1 * (d2 - d1) / (y2 - y1)
  } else NA_real_
  
  sat_pw_upper <- if (length(pos_pw_d) > 0) max(pos_pw_d) else NA_real_
  
  deriv_summary <- data.frame(
    Response               = resp_label,
    d_max_slope            = round(deriv_df$d_bp[idx_max_slope], 3),
    Max_slope              = round(deriv_df$deriv[idx_max_slope], 2),
    Sig_pos_pw_range       = if (length(pos_pw_d) > 0)  sprintf("%.3f - %.3f", min(pos_pw_d),  max(pos_pw_d))  else "none",
    Sig_pos_sim_range      = if (length(pos_sim_d) > 0) sprintf("%.3f - %.3f", min(pos_sim_d), max(pos_sim_d)) else "none",
    Sig_neg_pw_range       = if (length(neg_pw_d) > 0)  sprintf("%.3f - %.3f", min(neg_pw_d),  max(neg_pw_d))  else "none",
    Sig_neg_sim_range      = if (length(neg_sim_d) > 0) sprintf("%.3f - %.3f", min(neg_sim_d), max(neg_sim_d)) else "none",
    d_at_curve_peak        = round(deriv_df$d_bp[idx_peak_fit], 3),
    d_deriv_zero_cross     = round(d_zero_deriv, 3),
    n_obs_above_sat_pw     = if (!is.na(sat_pw_upper)) sum(dat_use$d_bp > sat_pw_upper) else NA_integer_,
    pct_obs_above_sat_pw   = if (!is.na(sat_pw_upper)) round(mean(dat_use$d_bp > sat_pw_upper) * 100, 1) else NA_real_,
    n_obs_above_curve_peak = sum(dat_use$d_bp > deriv_df$d_bp[idx_peak_fit]),
    pct_obs_above_peak     = round(mean(dat_use$d_bp > deriv_df$d_bp[idx_peak_fit]) * 100, 1),
    Crit_sim_95            = round(deriv_df$crit_sim[1], 3),
    stringsAsFactors       = FALSE
  )
  
  # B. Formal parametric / threshold / saturation model comparison (ML)
  m_lin_ml   <- mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_bp + ", base_rhs)), data = dat_use, method = "ML")
  m_lin_reml <- mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_bp + ", base_rhs)), data = dat_use, method = "REML")
  
  dat_log    <- dplyr::mutate(dat_use, log_d = log(d_bp))
  m_log_ml   <- mgcv::gam(stats::as.formula(paste0(resp_col, " ~ log_d + ", base_rhs)), data = dat_log, method = "ML")
  m_log_reml <- mgcv::gam(stats::as.formula(paste0(resp_col, " ~ log_d + ", base_rhs)), data = dat_log, method = "REML")
  
  mm_ll <- function(K) {
    dat_tmp <- dplyr::mutate(dat_use, d_mm = d_bp / (K + d_bp))
    as.numeric(stats::logLik(mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_mm + ", base_rhs)),
                                       data = dat_tmp, method = "ML")))
  }
  K_hat     <- stats::optimize(mm_ll, interval = c(0.01, 2.0), maximum = TRUE)$maximum
  dat_mm    <- dplyr::mutate(dat_use, d_mm = d_bp / (K_hat + d_bp))
  m_mm_ml   <- mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_mm + ", base_rhs)), data = dat_mm, method = "ML")
  m_mm_reml <- mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_mm + ", base_rhs)), data = dat_mm, method = "REML")
  
  tau_grid <- seq(0.15, 0.70, by = 0.005)
  lp_lls <- vapply(tau_grid, function(tv) {
    dat_tmp <- dplyr::mutate(dat_use, d_hinge = pmin(d_bp, tv))
    as.numeric(stats::logLik(mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_hinge + ", base_rhs)),
                                       data = dat_tmp, method = "ML")))
  }, numeric(1))
  tau_lp_hat <- tau_grid[which.max(lp_lls)]
  lp_ci_set  <- tau_grid[lp_lls >= (max(lp_lls) - stats::qchisq(0.95, df = 1) / 2)]
  tau_lp_ci  <- c(min(lp_ci_set), max(lp_ci_set))
  
  dat_lp    <- dplyr::mutate(dat_use, d_hinge = pmin(d_bp, tau_lp_hat))
  m_lp_ml   <- mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_hinge + ", base_rhs)), data = dat_lp, method = "ML")
  m_lp_reml <- mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_hinge + ", base_rhs)), data = dat_lp, method = "REML")
  lp_slope  <- summary(m_lp_reml)$p.table["d_hinge", ]
  
  bs_lls <- vapply(tau_grid, function(tv) {
    dat_tmp <- dplyr::mutate(dat_use, d_excess = pmax(0, d_bp - tv))
    as.numeric(stats::logLik(mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_bp + d_excess + ", base_rhs)),
                                       data = dat_tmp, method = "ML")))
  }, numeric(1))
  tau_bs_hat <- tau_grid[which.max(bs_lls)]
  bs_ci_set  <- tau_grid[bs_lls >= (max(bs_lls) - stats::qchisq(0.95, df = 1) / 2)]
  tau_bs_ci  <- c(min(bs_ci_set), max(bs_ci_set))
  
  dat_bs    <- dplyr::mutate(dat_use, d_excess = pmax(0, d_bp - tau_bs_hat))
  m_bs_ml   <- mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_bp + d_excess + ", base_rhs)), data = dat_bs, method = "ML")
  m_bs_reml <- mgcv::gam(stats::as.formula(paste0(resp_col, " ~ d_bp + d_excess + ", base_rhs)), data = dat_bs, method = "REML")
  
  pt_bs  <- summary(m_bs_reml)$p.table
  V_bs   <- stats::vcov(m_bs_reml)
  b1_est <- pt_bs["d_bp", "Estimate"];     b1_p <- pt_bs["d_bp", "Pr(>|t|)"]
  g_est  <- pt_bs["d_excess", "Estimate"]
  b2_est <- b1_est + g_est
  b2_se  <- sqrt(V_bs["d_bp", "d_bp"] + V_bs["d_excess", "d_excess"] + 2 * V_bs["d_bp", "d_excess"])
  b2_t   <- b2_est / b2_se
  b2_p   <- 2 * stats::pt(-abs(b2_t), df = m_bs_reml$df.residual)
  
  make_shape_row <- function(label, m_ml, m_reml, extra_df = 0, param_note = "") {
    sr <- summary(m_reml)
    data.frame(
      Response     = resp_label,
      Shape_Model  = label,
      df_ML        = round(as.numeric(attr(stats::logLik(m_ml), "df")) + extra_df, 2),
      logLik_ML    = round(as.numeric(stats::logLik(m_ml)), 2),
      AIC_ML       = round(stats::AIC(m_ml) + 2 * extra_df, 2),
      Adj_R2_REML  = round(sr$r.sq, 3),
      Dev_expl_pct = round(sr$dev.expl * 100, 2),
      Key_Params   = param_note,
      stringsAsFactors = FALSE
    )
  }
  
  shape_tab <- dplyr::bind_rows(
    make_shape_row("S1: Linear (d)", m_lin_ml, m_lin_reml, 0,
                   sprintf("slope = %.3f +/- %.3f (p < 0.001)",
                           summary(m_lin_reml)$p.table["d_bp", "Estimate"],
                           summary(m_lin_reml)$p.table["d_bp", "Std. Error"])),
    make_shape_row("S2: Logarithmic (log d)", m_log_ml, m_log_reml, 0,
                   sprintf("slope = %.3f +/- %.3f (p < 0.001)",
                           summary(m_log_reml)$p.table["log_d", "Estimate"],
                           summary(m_log_reml)$p.table["log_d", "Std. Error"])),
    make_shape_row("S3: Asymptotic MM (d / (K + d))", m_mm_ml, m_mm_reml, 1,
                   sprintf("K = %.3f; gain = %.3f +/- %.3f",
                           K_hat,
                           summary(m_mm_reml)$p.table["d_mm", "Estimate"],
                           summary(m_mm_reml)$p.table["d_mm", "Std. Error"])),
    make_shape_row("S4: Linear-Plateau (min(d, tau))", m_lp_ml, m_lp_reml, 1,
                   sprintf("tau = %.3f (95%% CI: %.3f-%.3f); slope_pre = %.2f +/- %.2f (p < 0.001)",
                           tau_lp_hat, tau_lp_ci[1], tau_lp_ci[2], lp_slope["Estimate"], lp_slope["Std. Error"])),
    make_shape_row("S5: Broken-Stick (2 slopes)", m_bs_ml, m_bs_reml, 1,
                   sprintf("tau = %.3f (95%% CI: %.3f-%.3f); b1 = %.2f (p=%.3g), b2 = %.2f +/- %.2f (t=%.2f, p=%.3f)",
                           tau_bs_hat, tau_bs_ci[1], tau_bs_ci[2], b1_est, b1_p, b2_est, b2_se, b2_t, b2_p)),
    make_shape_row("S6: Thin-Plate GAM s(d, k=6)", m_gam_ml, m_gam_reml, 0,
                   sprintf("edf = %.2f, F = %.2f (p < 0.001)",
                           summary(m_gam_reml)$s.table["s(d_bp)", "edf"],
                           summary(m_gam_reml)$s.table["s(d_bp)", "F"]))
  )
  
  shape_tab$Delta_AIC <- round(shape_tab$AIC_ML - min(shape_tab$AIC_ML), 2)
  shape_tab$Weight    <- round(exp(-0.5 * shape_tab$Delta_AIC) / sum(exp(-0.5 * shape_tab$Delta_AIC)), 3)
  shape_tab <- shape_tab %>%
    dplyr::arrange(AIC_ML) %>%
    dplyr::select(Response, Shape_Model, df_ML, logLik_ML, AIC_ML, Delta_AIC, Weight,
                  Adj_R2_REML, Dev_expl_pct, Key_Params)
  
  # C. Consistency across sampling years & river sections
  cons_specs <- list(
    C0_global       = paste0(resp_col, " ~ s(d_bp, k = 6, bs = 'tp') + ", base_rhs),
    C1_year_diff    = paste0(resp_col, " ~ s(d_bp, k = 6, bs = 'tp') + s(d_bp, by = year_o, k = 6, bs = 'tp') + ", base_rhs),
    C2_year_by      = paste0(resp_col, " ~ s(d_bp, by = year_f, k = 6, bs = 'tp') + ", base_rhs),
    C3_year_fs      = paste0(resp_col, " ~ s(d_bp, k = 6, bs = 'tp') + s(d_bp, year_f, bs = 'fs', k = 6, m = 1) + ", base_rhs),
    C4_section_diff = paste0(resp_col, " ~ s(d_bp, k = 6, bs = 'tp') + s(d_bp, by = section_o, k = 6, bs = 'tp') + ", base_rhs),
    C5_section_by   = paste0(resp_col, " ~ s(d_bp, by = section, k = 6, bs = 'tp') + ", base_rhs),
    C6_section_fs   = paste0(resp_col, " ~ s(d_bp, k = 6, bs = 'tp') + s(d_bp, section, bs = 'fs', k = 6, m = 1) + ", base_rhs)
  )
  
  cons_ml   <- lapply(cons_specs, function(f) mgcv::gam(stats::as.formula(f), data = dat_use, method = "ML"))
  cons_reml <- lapply(cons_specs, function(f) mgcv::gam(stats::as.formula(f), data = dat_use, method = "REML"))
  
  cons_aic_tab <- do.call(rbind, lapply(names(cons_specs), function(mn) {
    m_ml   <- cons_ml[[mn]]
    m_reml <- cons_reml[[mn]]
    sr     <- summary(m_reml)
    data.frame(
      Response     = resp_label,
      Model        = mn,
      df_ML        = round(as.numeric(attr(stats::logLik(m_ml), "df")), 2),
      logLik_ML    = round(as.numeric(stats::logLik(m_ml)), 2),
      AIC_ML       = round(stats::AIC(m_ml), 2),
      Adj_R2_REML  = round(sr$r.sq, 3),
      Dev_expl_pct = round(sr$dev.expl * 100, 2),
      stringsAsFactors = FALSE
    )
  }))
  cons_aic_tab$Delta_AIC_vs_Global <- round(
    cons_aic_tab$AIC_ML - cons_aic_tab$AIC_ML[cons_aic_tab$Model == "C0_global"], 2
  )
  cons_aic_tab$Delta_AIC_best <- round(cons_aic_tab$AIC_ML - min(cons_aic_tab$AIC_ML), 2)
  cons_aic_tab$Weight <- round(
    exp(-0.5 * cons_aic_tab$Delta_AIC_best) / sum(exp(-0.5 * cons_aic_tab$Delta_AIC_best)), 3
  )
  cons_aic_tab <- cons_aic_tab %>% dplyr::arrange(AIC_ML)
  
  extract_s_rows <- function(m, label) {
    st     <- summary(m)$s.table
    st_sub <- st[!grepl("station|month_f", rownames(st)), , drop = FALSE]
    data.frame(
      Response = resp_label, Model = label, Term = rownames(st_sub),
      edf      = round(st_sub[, "edf"], 2),
      Ref_df   = round(st_sub[, "Ref.df"], 2),
      F_stat   = round(st_sub[, "F"], 2),
      p_value  = ifelse(st_sub[, "p-value"] < 0.001, "<0.001", sprintf("%.4f", st_sub[, "p-value"])),
      stringsAsFactors = FALSE
    )
  }
  
  group_smooths_tab <- dplyr::bind_rows(
    extract_s_rows(cons_reml$C0_global,       "C0: Global smooth"),
    extract_s_rows(cons_reml$C1_year_diff,    "C1: Year diff smooths (vs 2009)"),
    extract_s_rows(cons_reml$C2_year_by,      "C2: Separate smooths by year"),
    extract_s_rows(cons_reml$C4_section_diff, "C4: Section diff smooths (vs upper)"),
    extract_s_rows(cons_reml$C5_section_by,   "C5: Separate smooths by section")
  )
  
  list(
    deriv_df          = deriv_df,
    deriv_summary     = deriv_summary,
    shape_tab         = shape_tab,
    cons_aic_tab      = cons_aic_tab,
    group_smooths_tab = group_smooths_tab,
    tau_lp            = c(est = tau_lp_hat, lwr = tau_lp_ci[1], upr = tau_lp_ci[2]),
    cons_reml         = cons_reml
  )
}

shape_tp <- run_shape_consistency_suite(dat_shape, "ln_rue_tp", "ln(RUE_TP)")
shape_tn <- run_shape_consistency_suite(dat_shape, "ln_rue_tn", "ln(RUE_TN)")

tab_s10_deriv   <- dplyr::bind_rows(shape_tp$deriv_summary,     shape_tn$deriv_summary)
tab_s10_shape   <- dplyr::bind_rows(shape_tp$shape_tab,         shape_tn$shape_tab)
tab_s10_cons    <- dplyr::bind_rows(shape_tp$cons_aic_tab,      shape_tn$cons_aic_tab)
tab_s10_gsmooth <- dplyr::bind_rows(shape_tp$group_smooths_tab, shape_tn$group_smooths_tab)

cat("\n--- TABLE S10a: GAM FIRST-DERIVATIVE REGIMES & SATURATION ---\n")
print(tab_s10_deriv, row.names = FALSE)
cat("\n--- TABLE S10b: PARAMETRIC SHAPE / THRESHOLD MODEL COMPARISON ---\n")
print(tab_s10_shape, row.names = FALSE)
cat("\n--- TABLE S10c: CONSISTENCY ACROSS YEARS & SECTIONS (ML AIC) ---\n")
print(tab_s10_cons, row.names = FALSE)
cat("\n--- TABLE S10d: DIFFERENCE & GROUP-SPECIFIC SMOOTHS (REML) ---\n")
print(tab_s10_gsmooth, row.names = FALSE)

write.csv(tab_s10_deriv,   tab_path("Table_S10a_Dominance_Derivatives.csv"),     row.names = FALSE)
write.csv(tab_s10_shape,   tab_path("Table_S10b_Dominance_Shape_Models.csv"),    row.names = FALSE)
write.csv(tab_s10_cons,    tab_path("Table_S10c_Dominance_Consistency_AIC.csv"), row.names = FALSE)
write.csv(tab_s10_gsmooth, tab_path("Table_S10d_Dominance_Group_Smooths.csv"),   row.names = FALSE)

# --- Figure S5: Derivatives, thresholds & year/section consistency ---
predict_group_curves <- function(mod, dat_use, group_col, n = 120) {
  lvls          <- levels(dat_use[[group_col]])
  sm_labels     <- vapply(mod$smooth, function(sm) sm$label, character(1))
  exclude_terms <- sm_labels[grepl("station|month_f", sm_labels)]
  
  do.call(rbind, lapply(lvls, function(lv) {
    sub   <- dat_use[dat_use[[group_col]] == lv, , drop = FALSE]
    d_seq <- seq(min(sub$d_bp), max(sub$d_bp), length.out = n)
    nd <- data.frame(
      d_bp    = d_seq,
      section = factor(rep(levels(dat_use$section)[1], n), levels = levels(dat_use$section)),
      station = factor(rep(levels(dat_use$station)[1], n), levels = levels(dat_use$station)),
      month_f = factor(rep(levels(dat_use$month_f)[1], n), levels = levels(dat_use$month_f)),
      year_f  = factor(rep(levels(dat_use$year_f)[1],  n), levels = levels(dat_use$year_f))
    )
    nd[[group_col]] <- factor(rep(lv, n), levels = lvls)
    pr <- stats::predict(mod, newdata = nd, se.fit = TRUE,
                         exclude = exclude_terms, newdata.guaranteed = TRUE)
    data.frame(
      Group = lv, d_bp = d_seq,
      fit = as.numeric(pr$fit),
      lwr = as.numeric(pr$fit - 1.96 * pr$se.fit),
      upr = as.numeric(pr$fit + 1.96 * pr$se.fit),
      stringsAsFactors = FALSE
    )
  })) %>%
    dplyr::mutate(Group = factor(Group, levels = lvls))
}

plot_deriv_panel <- function(res_obj, ylab_expr, title_lbl) {
  df      <- res_obj$deriv_df
  tau_est <- res_obj$tau_lp["est"]
  tau_lwr <- res_obj$tau_lp["lwr"]
  tau_upr <- res_obj$tau_lp["upr"]
  
  ggplot(df, aes(x = d_bp, y = deriv)) +
    annotate("rect", xmin = tau_lwr, xmax = tau_upr, ymin = -Inf, ymax = Inf,
             fill = "#E69F00", alpha = 0.14) +
    geom_vline(xintercept = tau_est, linetype = "dashed", colour = "#D55E00", linewidth = 0.7) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey35", linewidth = 0.7) +
    geom_ribbon(aes(ymin = deriv_sim_lwr, ymax = deriv_sim_upr), fill = "grey75", alpha = 0.45) +
    geom_ribbon(aes(ymin = deriv_pw_lwr,  ymax = deriv_pw_upr),  fill = "#0072B2", alpha = 0.25) +
    geom_line(colour = "grey30", linewidth = 0.8) +
    geom_line(data = dplyr::filter(df, sig_pos_pw), colour = "#0072B2", linewidth = 1.4) +
    labs(x = "Berger-Parker dominance (d)", y = ylab_expr, title = title_lbl) +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 11))
}

okabe_3 <- c("#0072B2", "#E69F00", "#009E73")

plot_group_panel <- function(res_obj, model_name, group_col, legend_title, ylab_expr, title_lbl) {
  df <- predict_group_curves(res_obj$cons_reml[[model_name]], dat_shape, group_col)
  ggplot(df, aes(x = d_bp, y = fit, colour = Group, fill = Group)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.16, colour = NA) +
    geom_line(linewidth = 0.95) +
    scale_colour_manual(name = legend_title, values = okabe_3) +
    scale_fill_manual(name = legend_title,   values = okabe_3) +
    labs(x = "Berger-Parker dominance (d)", y = ylab_expr, title = title_lbl) +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 11),
          legend.position = "bottom")
}

fig_s5 <- (
  plot_deriv_panel(shape_tp, expression(d * ln(RUE[TP]) / d * italic(d)), "A. Rate of change: ln(RUE_TP)") |
    plot_deriv_panel(shape_tn, expression(d * ln(RUE[TN]) / d * italic(d)), "B. Rate of change: ln(RUE_TN)")
) / (
  (plot_group_panel(shape_tp, "C2_year_by", "year_f", "Year", expression(ln(RUE[TP])), "C. By year: ln(RUE_TP)") |
     plot_group_panel(shape_tn, "C2_year_by", "year_f", "Year", expression(ln(RUE[TN])), "D. By year: ln(RUE_TN)")) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom")
) / (
  (plot_group_panel(shape_tp, "C5_section_by", "section", "Section", expression(ln(RUE[TP])), "E. By section: ln(RUE_TP)") |
     plot_group_panel(shape_tn, "C5_section_by", "section", "Section", expression(ln(RUE[TN])), "F. By section: ln(RUE_TN)")) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom")
)

ggsave(fig_path("Figure_S5_Dominance_Shape_Consistency.png"),
       plot = fig_s5, width = 185, height = 225, units = "mm", dpi = 600, bg = "white")

# ------------------------------------------------------------------------------
# 8. SPATIOTEMPORAL AUTOCORRELATION DIAGNOSTICS & GAM SENSITIVITY (TABLES S4-S5, FIG S3)
# ------------------------------------------------------------------------------
diagnose_spatiotemporal_autocorr <- function(model_name, model_obj, dat,
                                             dist_col = "rkm", station_col = "station",
                                             year_col = "year_f", month_col = "month") {
  res <- as.numeric(stats::residuals(model_obj, type = "pearson"))
  stopifnot(length(res) == nrow(dat))
  
  df <- data.frame(
    res     = res,
    dist_km = as.numeric(dat[[dist_col]]),
    station = as.character(dat[[station_col]]),
    year    = as.integer(as.character(dat[[year_col]])),
    month   = as.integer(as.character(dat[[month_col]])),
    stringsAsFactors = FALSE
  )
  df$ym <- paste(df$year, sprintf("%02d", df$month), sep = "_")
  
  # A. DHARMa uniformity & dispersion
  sim <- DHARMa::simulateResiduals(model_obj, plot = FALSE)
  dharma_unif_p <- DHARMa::testUniformity(sim, plot = FALSE)$p.value
  dharma_disp_p <- DHARMa::testDispersion(sim, plot = FALSE)$p.value
  
  # B. Station-level Moran's I on time-averaged residuals along rkm
  st_agg <- df %>%
    dplyr::group_by(station) %>%
    dplyr::summarise(mean_res = mean(res, na.rm = TRUE), dist_km = mean(dist_km, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(dist_km)
  mi_station <- calc_moran_1d(st_agg$mean_res, st_agg$dist_km)
  
  # C. Campaign-specific (same-date) Moran's I & adjacent-station lag-1 correlation
  ym_list <- split(df, df$ym)
  ym_stats <- do.call(rbind, lapply(names(ym_list), function(k) {
    sub   <- ym_list[[k]] %>% dplyr::arrange(dist_km)
    mi    <- calc_moran_1d(sub$res, sub$dist_km)
    adj_r <- if (nrow(sub) >= 6) stats::cor(sub$res[-nrow(sub)], sub$res[-1], use = "complete.obs") else NA_real_
    data.frame(ym = k, n = nrow(sub), moran_I = mi["I"], moran_p = mi["p"], adj_r = adj_r, stringsAsFactors = FALSE)
  }))
  ym_stats$moran_p_fdr <- stats::p.adjust(ym_stats$moran_p, method = "BH")
  
  # D. Spatial correlogram across 100-km distance classes (same date)
  bin_breaks <- c(0, 100, 200, 300, 400, 500, 800)
  bin_labels <- c("0-100", "100-200", "200-300", "300-400", "400-500", ">500")
  pair_df <- do.call(rbind, lapply(ym_list, function(sub) {
    n <- nrow(sub)
    if (n < 4) return(NULL)
    idx <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
    data.frame(dist_km = abs(sub$dist_km[idx[, 1]] - sub$dist_km[idx[, 2]]),
               r1 = sub$res[idx[, 1]], r2 = sub$res[idx[, 2]])
  }))
  pair_df$dist_bin <- cut(pair_df$dist_km, breaks = bin_breaks, labels = bin_labels, right = TRUE)
  spatial_correl <- pair_df %>%
    dplyr::filter(!is.na(dist_bin)) %>%
    dplyr::group_by(dist_bin) %>%
    dplyr::summarise(n_pairs = dplyr::n(), r_corr = stats::cor(r1, r2, use = "complete.obs"), .groups = "drop") %>%
    dplyr::mutate(model = model_name)
  
  # E. Within-station temporal autocorrelation (consecutive Mar-Oct months)
  temp_pairs <- df %>%
    dplyr::arrange(station, year, month) %>%
    dplyr::group_by(station, year) %>%
    dplyr::mutate(
      month_diff = month - dplyr::lag(month),
      res_lag1   = dplyr::lag(res),
      res_lag2   = ifelse(month - dplyr::lag(month, 2) == 2, dplyr::lag(res, 2), NA_real_),
      res_lag3   = ifelse(month - dplyr::lag(month, 3) == 3, dplyr::lag(res, 3), NA_real_)
    ) %>%
    dplyr::ungroup()
  
  lag1_df   <- temp_pairs %>% dplyr::filter(month_diff == 1, is.finite(res), is.finite(res_lag1))
  lag1_test <- stats::cor.test(lag1_df$res, lag1_df$res_lag1)
  
  st_lag1 <- lag1_df %>%
    dplyr::group_by(station) %>%
    dplyr::summarise(
      n_pairs = dplyr::n(),
      r_lag1  = ifelse(dplyr::n() >= 5, stats::cor(res, res_lag1), NA_real_),
      p_lag1  = ifelse(dplyr::n() >= 5, stats::cor.test(res, res_lag1)$p.value, NA_real_),
      .groups = "drop"
    )
  st_lag1$p_fdr <- stats::p.adjust(st_lag1$p_lag1, method = "BH")
  
  temp_acf_df <- data.frame(
    model   = model_name,
    lag     = 1:3,
    acf     = c(
      stats::cor(lag1_df$res, lag1_df$res_lag1, use = "complete.obs"),
      stats::cor(temp_pairs$res, temp_pairs$res_lag2, use = "complete.obs"),
      stats::cor(temp_pairs$res, temp_pairs$res_lag3, use = "complete.obs")
    ),
    n_pairs = c(nrow(lag1_df), sum(is.finite(temp_pairs$res_lag2)), sum(is.finite(temp_pairs$res_lag3)))
  )
  
  # F. Campaign-aggregated DHARMa Durbin-Watson test
  df$time_idx <- (df$year - min(df$year)) * 12 + df$month
  sim_time <- tryCatch(DHARMa::recalculateResiduals(sim, group = df$time_idx), error = function(e) NULL)
  dharma_temp_p <- if (!is.null(sim_time)) {
    tryCatch(
      DHARMa::testTemporalAutocorrelation(sim_time, time = sort(unique(df$time_idx)), plot = FALSE)$p.value,
      error = function(e) NA_real_
    )
  } else NA_real_
  
  summary_row <- data.frame(
    Model                 = model_name,
    N                     = nrow(df),
    DHARMa_unif_p         = round(dharma_unif_p, 4),
    DHARMa_disp_p         = round(dharma_disp_p, 4),
    Station_Moran_I       = round(mi_station["I"], 3),
    Station_Moran_p       = round(mi_station["p"], 4),
    Date_Moran_I_median   = round(stats::median(ym_stats$moran_I, na.rm = TRUE), 3),
    Date_Moran_sig_raw    = sprintf("%d/%d", sum(ym_stats$moran_p < 0.05, na.rm = TRUE), sum(!is.na(ym_stats$moran_p))),
    Date_Moran_sig_FDR    = sprintf("%d/%d", sum(ym_stats$moran_p_fdr < 0.05, na.rm = TRUE), sum(!is.na(ym_stats$moran_p_fdr))),
    Date_AdjStation_r_med = round(stats::median(ym_stats$adj_r, na.rm = TRUE), 3),
    Temp_Lag1_r_pooled    = round(unname(lag1_test$estimate), 3),
    Temp_Lag1_p_pooled    = round(lag1_test$p.value, 4),
    Temp_Lag1_station_med = round(stats::median(st_lag1$r_lag1, na.rm = TRUE), 3),
    Temp_Station_sig_FDR  = sprintf("%d/%d", sum(st_lag1$p_fdr < 0.05, na.rm = TRUE), sum(!is.na(st_lag1$p_fdr))),
    DHARMa_Temp_DW_p      = round(dharma_temp_p, 4),
    stringsAsFactors      = FALSE
  )
  
  list(summary = summary_row, spatial_correl = spatial_correl, temp_acf = temp_acf_df)
}

diag_results <- list()
for (nm in names(rue_mods)) {
  diag_results[[paste0("GAM_", nm)]] <- diagnose_spatiotemporal_autocorr(
    model_name = paste0("GAM_", nm), model_obj = rue_mods[[nm]]$final,
    dat = rue_mods[[nm]]$data, dist_col = "rkm"
  )
}
for (nm in names(lmm_list)) {
  diag_results[[paste0("LMM_", nm)]] <- diagnose_spatiotemporal_autocorr(
    model_name = paste0("LMM_", nm), model_obj = lmm_list[[nm]]$base_lmer,
    dat = lmm_list[[nm]]$data, dist_col = "distancefs"
  )
}

autocorr_diag_table <- do.call(rbind, lapply(diag_results, `[[`, "summary"))
rownames(autocorr_diag_table) <- NULL
cat("\n--- TABLE S4: RESIDUAL SPATIAL & TEMPORAL DIAGNOSTICS ---\n")
print(autocorr_diag_table, row.names = FALSE)
write.csv(autocorr_diag_table, tab_path("Table_S4_Autocorrelation_Diagnostics.csv"), row.names = FALSE)

# --- Figure S3: Spatial correlograms & within-station temporal ACF ---
spatial_correl_all <- do.call(rbind, lapply(diag_results, `[[`, "spatial_correl"))
temp_acf_all       <- do.call(rbind, lapply(diag_results, `[[`, "temp_acf")) %>%
  dplyr::mutate(ci95 = 1.96 / sqrt(n_pairs))

p_sp_correl <- ggplot(spatial_correl_all, aes(x = dist_bin, y = r_corr, group = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_line(linewidth = 0.7, colour = "#2C3E50") +
  geom_point(size = 2, colour = "#2C3E50") +
  facet_wrap(~ model, ncol = 4) +
  labs(x = "Inter-station longitudinal distance class (km)",
       y = "Same-date residual correlation (r)",
       title = "A. Residual spatial correlograms (within sampling dates)") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_rect(fill = "grey94"))

p_tmp_acf <- ggplot(temp_acf_all, aes(x = factor(lag), y = acf)) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_hline(aes(yintercept = ci95), linetype = "dashed", colour = "#B03A2E") +
  geom_hline(aes(yintercept = -ci95), linetype = "dashed", colour = "#B03A2E") +
  geom_col(width = 0.45, fill = "#34495E", alpha = 0.85) +
  facet_wrap(~ model, ncol = 4) +
  labs(x = "Monthly lag within station x year",
       y = "Residual autocorrelation (r)",
       title = "B. Within-station temporal residual autocorrelation (dashed = 95% null bounds)") +
  theme_bw(base_size = 10) +
  theme(strip.background = element_rect(fill = "grey94"))

fig_s3 <- p_sp_correl / p_tmp_acf + plot_layout(heights = c(1.15, 1))
ggsave(fig_path("Figure_S3_Autocorrelation_Diagnostics.png"), fig_s3,
       width = 24, height = 16, units = "cm", dpi = 300, bg = "white")

# Table S5: GAM spatiotemporal sensitivity (AR(1), s(rkm) + AR(1), campaign-specific s(rkm, ym, fs) + AR(1))
fit_gam_spatiotemporal_sensitivity <- function(nm, mod_obj, rho_est) {
  dat          <- mod_obj$data
  dat$year_num <- as.integer(as.character(dat$year_f))
  dat$ym       <- factor(paste(dat$year_num, sprintf("%02d", dat$month), sep = "_"))
  dat <- dat %>%
    dplyr::arrange(station, year_num, month) %>%
    dplyr::group_by(station, year_num) %>%
    dplyr::mutate(ar_start = dplyr::row_number() == 1 | (month - dplyr::lag(month)) != 1) %>%
    dplyr::ungroup() %>%
    as.data.frame()
  
  rho_use   <- max(0, min(0.90, ifelse(is.na(rho_est), 0, rho_est)))
  form_base <- stats::formula(mod_obj$final)
  environment(form_base) <- environment()
  
  m_ar1 <- mgcv::bam(form_base, data = dat, method = "fREML", rho = rho_use, AR.start = ar_start)
  
  has_rkm     <- grepl("s\\(rkm", paste(deparse(form_base), collapse = " "))
  form_sp_ar1 <- if (has_rkm) form_base else stats::update(form_base, . ~ . + s(rkm, k = 6))
  environment(form_sp_ar1) <- environment()
  m_sp_ar1 <- mgcv::bam(form_sp_ar1, data = dat, method = "fREML", rho = rho_use, AR.start = ar_start)
  
  pred       <- mod_obj$predictor
  resp       <- mod_obj$response
  focal_term <- if (mod_obj$selected_model %in% c("linear", "linear_rkm")) pred else paste0("s(", pred, ", k = 6)")
  form_fs    <- stats::as.formula(paste0(
    resp, " ~ ", focal_term, " + section + s(station, bs = 're') + s(rkm, ym, bs = 'fs', k = 5)"
  ))
  environment(form_fs) <- environment()
  m_fs_ar1 <- mgcv::bam(form_fs, data = dat, method = "fREML", rho = rho_use, AR.start = ar_start)
  
  res_fs  <- as.numeric(stats::residuals(m_fs_ar1, type = "pearson"))
  ym_list <- split(data.frame(res = res_fs, rkm = dat$rkm), dat$ym)
  ym_mi   <- do.call(rbind, lapply(ym_list, function(sub) {
    mi <- calc_moran_1d(sub$res, sub$rkm)
    data.frame(I = mi["I"], p = mi["p"])
  }))
  ym_mi$p_fdr <- stats::p.adjust(ym_mi$p, method = "BH")
  post_note <- sprintf("Post-fit med I=%.3f (%d/%d FDR sig)",
                       stats::median(ym_mi$I, na.rm = TRUE),
                       sum(ym_mi$p_fdr < 0.05, na.rm = TRUE),
                       sum(!is.na(ym_mi$p_fdr)))
  
  extract_row <- function(m, spec_label, note = "") {
    s <- summary(m)
    if (pred %in% rownames(s$p.table)) {
      data.frame(
        Model = nm, Spec = spec_label, rho_AR1 = round(rho_use, 3), Term_type = "linear",
        Est_or_edf = sprintf("%.4f +/- %.4f", s$p.table[pred, 1], s$p.table[pred, 2]),
        Stat       = sprintf("t = %.2f", s$p.table[pred, 3]),
        p_val      = ifelse(s$p.table[pred, 4] < 0.001, "<0.001", sprintf("%.4f", s$p.table[pred, 4])),
        Note       = note, stringsAsFactors = FALSE
      )
    } else {
      srow <- paste0("s(", pred, ")")
      data.frame(
        Model = nm, Spec = spec_label, rho_AR1 = round(rho_use, 3), Term_type = "smooth",
        Est_or_edf = sprintf("edf = %.2f", s$s.table[srow, "edf"]),
        Stat       = sprintf("F = %.2f", s$s.table[srow, "F"]),
        p_val      = ifelse(s$s.table[srow, "p-value"] < 0.001, "<0.001", sprintf("%.4f", s$s.table[srow, "p-value"])),
        Note       = note, stringsAsFactors = FALSE
      )
    }
  }
  
  rbind(
    extract_row(mod_obj$final, "1. Primary GAM (REML)"),
    extract_row(m_ar1,         "2. GAM + AR(1) (bam)"),
    extract_row(m_sp_ar1,      "3. GAM + s(rkm) + AR(1)"),
    extract_row(m_fs_ar1,      "4. GAM + s(rkm, ym, fs) + AR(1)", post_note)
  )
}

gam_sens_tab <- do.call(rbind, lapply(names(rue_mods), function(nm) {
  rho_val <- diag_results[[paste0("GAM_", nm)]]$summary$Temp_Lag1_r_pooled
  fit_gam_spatiotemporal_sensitivity(nm, rue_mods[[nm]], rho_val)
}))
cat("\n--- TABLE S5: GAM SPATIOTEMPORAL AUTOCORRELATION SENSITIVITY ---\n")
print(gam_sens_tab, row.names = FALSE)
write.csv(gam_sens_tab, tab_path("Table_S5_GAM_Autocorrelation_Sensitivity.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 9. RUE RATIO DECOMPOSITION, RATIO-FREE ANCOVA & BIOMASS-PROXY VALIDATION
# ------------------------------------------------------------------------------
dat_ratio <- r_mod %>%
  dplyr::mutate(
    ln_chla    = ifelse(chl_ug  > 0, log(chl_ug),  NA_real_),
    ln_tp_ug   = ifelse(tp_ug   > 0, log(tp_ug),   NA_real_),
    ln_tn_ug   = ifelse(tn_ug   > 0, log(tn_ug),   NA_real_),
    ln_biom    = ifelse(totbiom > 0, log(totbiom), NA_real_),
    ln_brue_tp = ln_biom - ln_tp_ug,
    ln_brue_tn = ln_biom - ln_tn_ug
  )

cat("\n--- DISSOLVED NUTRIENT DEPLETION & CHL-A CORRELATIONS ---\n")
for (cn in c("srp_mg", "din_mg", "tp_mg", "tn_mg")) {
  v <- dat_ratio[[cn]][is.finite(dat_ratio[[cn]])]
  if (cn %in% c("srp_mg", "din_mg")) {
    cat(sprintf("%s: n=%d, min=%.4f, median=%.4f, max=%.4f, %%<=0.01=%.1f%%, CV=%.2f\n",
                cn, length(v), min(v), stats::median(v), max(v),
                mean(v <= 0.01) * 100, stats::sd(v) / mean(v)))
  }
  ok <- is.finite(dat_ratio$ln_chla) & is.finite(dat_ratio[[cn]]) & dat_ratio[[cn]] > 0
  if (sum(ok) > 10) {
    ct <- stats::cor.test(dat_ratio$ln_chla[ok], log(dat_ratio[[cn]][ok]))
    cat(sprintf("  cor(ln_chla, ln(%s)): r = %.3f (p = %.4g, n = %d)\n",
                cn, ct$estimate, ct$p.value, sum(ok)))
  }
}

fit_ratio_sensitivity_gam <- function(resp, pred_term, extra_cov = NULL, label = "") {
  rhs <- paste(c(pred_term, extra_cov, "year_f + s(month, k = 6) + s(station, bs = 're')"), collapse = " + ")
  f   <- stats::as.formula(paste(resp, "~", rhs))
  vars_needed <- all.vars(f)
  d <- dat_ratio %>%
    dplyr::filter(dplyr::if_all(dplyr::all_of(vars_needed), ~ !is.na(.x) & (!is.numeric(.x) | is.finite(.x)))) %>%
    as.data.frame()
  
  m  <- mgcv::gam(f, data = d, method = "REML")
  sm <- summary(m)
  
  if (grepl("^s\\(", pred_term)) {
    row_idx <- grep("d_bp", rownames(sm$s.table))[1]
    est_txt <- sprintf("edf=%.2f", sm$s.table[row_idx, "edf"])
    stat_v  <- sm$s.table[row_idx, "F"]
    p_v     <- sm$s.table[row_idx, "p-value"]
  } else {
    est_txt <- sprintf("beta=%.4f +/- %.4f", sm$p.table[pred_term, "Estimate"], sm$p.table[pred_term, "Std. Error"])
    stat_v  <- sm$p.table[pred_term, "t value"]
    p_v     <- sm$p.table[pred_term, "Pr(>|t|)"]
  }
  
  nut_txt <- "-"
  if (!is.null(extra_cov) && extra_cov %in% rownames(sm$p.table)) {
    nut_txt <- sprintf("%.3f +/- %.3f (p=%s)",
                       sm$p.table[extra_cov, "Estimate"],
                       sm$p.table[extra_cov, "Std. Error"],
                       ifelse(sm$p.table[extra_cov, "Pr(>|t|)"] < 0.001, "<0.001",
                              sprintf("%.3f", sm$p.table[extra_cov, "Pr(>|t|)"])))
  }
  
  data.frame(
    Analysis       = label,
    Response       = resp,
    Predictor      = pred_term,
    N              = nrow(d),
    Focal_Term     = est_txt,
    Stat_t_or_F    = round(stat_v, 2),
    Focal_p        = ifelse(p_v < 0.001, "<0.001", sprintf("%.4f", p_v)),
    Nutrient_Slope = nut_txt,
    Dev_Exp_pct    = round(sm$dev.expl * 100, 1),
    stringsAsFactors = FALSE
  )
}

ratio_sens_results <- dplyr::bind_rows(
  fit_ratio_sensitivity_gam("ln_rue_tp",  "S",            NULL,       "Baseline RUE"),
  fit_ratio_sensitivity_gam("ln_rue_tn",  "S",            NULL,       "Baseline RUE"),
  fit_ratio_sensitivity_gam("ln_rue_tp",  "s(d_bp, k=6)", NULL,       "Baseline RUE"),
  fit_ratio_sensitivity_gam("ln_rue_tn",  "s(d_bp, k=6)", NULL,       "Baseline RUE"),
  fit_ratio_sensitivity_gam("ln_chla",    "S",            NULL,       "Numerator only (Chl-a)"),
  fit_ratio_sensitivity_gam("ln_tp_ug",   "S",            NULL,       "Denominator only (TP)"),
  fit_ratio_sensitivity_gam("ln_tn_ug",   "S",            NULL,       "Denominator only (TN)"),
  fit_ratio_sensitivity_gam("ln_chla",    "s(d_bp, k=6)", NULL,       "Numerator only (Chl-a)"),
  fit_ratio_sensitivity_gam("ln_tp_ug",   "s(d_bp, k=6)", NULL,       "Denominator only (TP)"),
  fit_ratio_sensitivity_gam("ln_tn_ug",   "s(d_bp, k=6)", NULL,       "Denominator only (TN)"),
  fit_ratio_sensitivity_gam("ln_chla",    "S",            "ln_tp_ug", "Ratio-free ANCOVA (+ln TP)"),
  fit_ratio_sensitivity_gam("ln_chla",    "S",            "ln_tn_ug", "Ratio-free ANCOVA (+ln TN)"),
  fit_ratio_sensitivity_gam("ln_chla",    "s(d_bp, k=6)", "ln_tp_ug", "Ratio-free ANCOVA (+ln TP)"),
  fit_ratio_sensitivity_gam("ln_chla",    "s(d_bp, k=6)", "ln_tn_ug", "Ratio-free ANCOVA (+ln TN)"),
  fit_ratio_sensitivity_gam("ln_brue_tp", "S",            NULL,       "Biomass RUE (Biom/TP)"),
  fit_ratio_sensitivity_gam("ln_brue_tn", "S",            NULL,       "Biomass RUE (Biom/TN)"),
  fit_ratio_sensitivity_gam("ln_brue_tp", "s(d_bp, k=6)", NULL,       "Biomass RUE (Biom/TP)"),
  fit_ratio_sensitivity_gam("ln_brue_tn", "s(d_bp, k=6)", NULL,       "Biomass RUE (Biom/TN)"),
  fit_ratio_sensitivity_gam("ln_biom",    "S",            "ln_tp_ug", "Ratio-free Biomass (+ln TP)"),
  fit_ratio_sensitivity_gam("ln_biom",    "s(d_bp, k=6)", "ln_tp_ug", "Ratio-free Biomass (+ln TP)")
)
cat("\n--- RUE RATIO DECOMPOSITION & BIOMASS SENSITIVITY ---\n")
print(ratio_sens_results, row.names = FALSE)
write.csv(ratio_sens_results, tab_path("Table_Aux_RUE_Ratio_Sensitivity.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 10. LONGITUDINAL SPATIAL GAM PLOTS (FIGURES 2, 3 & SUPPLEMENTARY FIGURE S2)
# ------------------------------------------------------------------------------
# Hydrological landmarks along the Loire River continuum:
#   Reservoir dams: Grangent (160 km), Villerest (240 km) [dashed]
#   Major tributary confluences: Allier (455 km), Cher (775 km) [dotted]
loire_landmarks <- data.frame(
  rkm  = c(160, 240, 455, 775),
  code = c("G", "V", "A", "C"),
  lty  = c("dashed", "dashed", "dotted", "dotted"),
  stringsAsFactors = FALSE
)

plot_spatial_gam_gg <- function(var, ylab, panel_letter, data = r_mod,
                                show_landmark_codes = FALSE,
                                hline_val = NULL, hline_label = NULL) {
  dat <- data %>%
    dplyr::filter(is.finite(.data[[var]]), is.finite(rkm), !is.na(year_f)) %>%
    dplyr::mutate(year_f = factor(year_f, levels = names(pal_year)))
  
  pred_df <- dplyr::bind_rows(lapply(levels(dat$year_f), function(yr) {
    d_yr   <- dat[dat$year_f == yr, , drop = FALSE]
    n_uniq <- length(unique(d_yr$rkm))
    if (nrow(d_yr) < 6 || n_uniq < 5) return(NULL)
    
    k_use <- min(10L, n_uniq - 1L)
    g  <- mgcv::gam(stats::as.formula(paste0(var, " ~ s(rkm, k = ", k_use, ", bs = 'tp')")),
                    data = d_yr, method = "REML")
    nd <- data.frame(rkm = seq(min(d_yr$rkm), max(d_yr$rkm), length.out = 200))
    pr <- stats::predict(g, newdata = nd, se.fit = TRUE)
    
    data.frame(
      rkm    = nd$rkm,
      fit    = as.numeric(pr$fit),
      lower  = as.numeric(pr$fit - 1.96 * pr$se.fit),
      upper  = as.numeric(pr$fit + 1.96 * pr$se.fit),
      year_f = factor(yr, levels = names(pal_year))
    )
  }))
  
  p <- ggplot() +
    geom_vline(xintercept = loire_landmarks$rkm, linetype = loire_landmarks$lty,
               colour = "grey45", linewidth = 0.55) +
    geom_point(data = dat, aes(x = rkm, y = .data[[var]], colour = year_f),
               alpha = 0.30, size = 1.15) +
    geom_ribbon(data = pred_df, aes(x = rkm, ymin = lower, ymax = upper, fill = year_f),
                alpha = 0.18, colour = NA, show.legend = FALSE) +
    geom_line(data = pred_df, aes(x = rkm, y = fit, colour = year_f),
              linewidth = 0.95, show.legend = FALSE) +
    scale_colour_manual(name = "observed samples", values = pal_year) +
    scale_fill_manual(values = pal_year, guide = "none") +
    guides(colour = guide_legend(override.aes = list(alpha = 0.9, size = 2.2))) +
    labs(x = "distance from source (km)", y = ylab, title = panel_letter) +
    theme_pub
  
  if (show_landmark_codes) {
    p <- p + geom_text(
      data = loire_landmarks, aes(x = rkm, y = Inf, label = code),
      inherit.aes = FALSE, vjust = 1.4, hjust = -0.25, size = 2.8,
      fontface = "bold", colour = "grey30"
    )
  }
  
  if (!is.null(hline_val)) {
    p <- p + geom_hline(yintercept = hline_val, linetype = "longdash",
                        colour = "#D55E00", linewidth = 0.6)
    if (!is.null(hline_label)) {
      p <- p + annotate("text", x = max(dat$rkm), y = hline_val, label = hline_label,
                        hjust = 1.02, vjust = -0.5, size = 2.8,
                        colour = "#D55E00", fontface = "italic")
    }
  }
  p
}

# Figure 2: Chl-a, taxonomic richness (S) & community dominance (d)
fig2 <- (
  plot_spatial_gam_gg("chl_ug", expression("Chl-" * italic(a) ~ "(" * mu * "g" ~ L^{-1} * ")"), "A", show_landmark_codes = TRUE) |
    plot_spatial_gam_gg("S",      "taxonomic richness (S)",                                      "B") |
    plot_spatial_gam_gg("d_bp",   "community dominance (d)",                                     "C")
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(fig_path("Figure_2_Longitudinal_Chl_S_d.png"), plot = fig2,
       width = 240, height = 105, units = "mm", dpi = 600, bg = "white")
ggsave(fig_path("Figure_2_Longitudinal_Chl_S_d.pdf"), plot = fig2,
       width = 240, height = 105, units = "mm", bg = "white")

# Figure 3: RUE_TP, RUE_TN & DIN:TP on natural-log scales
fig3 <- (
  plot_spatial_gam_gg("ln_rue_tp", expression(ln(RUE[TP])),            "A", show_landmark_codes = TRUE) |
    plot_spatial_gam_gg("ln_rue_tn", expression(ln(RUE[TN])),            "B") |
    plot_spatial_gam_gg("ln_din_tp", expression(ln("DIN:TP mass ratio")), "C",
                        hline_val = log(3.4), hline_label = "DIN:TP = 3.4")
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(fig_path("Figure_3_Longitudinal_RUE_DINTP.png"), plot = fig3,
       width = 240, height = 105, units = "mm", dpi = 600, bg = "white")
ggsave(fig_path("Figure_3_Longitudinal_RUE_DINTP.pdf"), plot = fig3,
       width = 240, height = 105, units = "mm", bg = "white")

# Supplementary Figure S2: Longitudinal physicochemical profiles
fig_s2 <- (
  plot_spatial_gam_gg("ln_tn",    expression(ln(TN) ~ "(" * mg ~ L^{-1} * ")"),       "A", show_landmark_codes = TRUE) |
    plot_spatial_gam_gg("ln_tp",    expression(ln(TP) ~ "(" * mg ~ L^{-1} * ")"),       "B") |
    plot_spatial_gam_gg("ln_din",   expression(ln(DIN) ~ "(" * mg ~ L^{-1} * ")"),      "C")
) / (
  plot_spatial_gam_gg("ln_srp",   expression(ln(SRP) ~ "(" * mg ~ L^{-1} * ")"),      "D") |
    plot_spatial_gam_gg("ln_turb",  expression(ln(turbidity) ~ "(NTU)"),                "E") |
    plot_spatial_gam_gg("raw_disc", expression(discharge ~ "(" * m^{3} ~ s^{-1} * ")"), "F")
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(fig_path("Figure_S2_Longitudinal_Environment.tiff"), plot = fig_s2,
       width = 240, height = 170, units = "mm", dpi = 600, compression = "lzw", bg = "white")
ggsave(fig_path("Figure_S2_Longitudinal_Environment.png"),  plot = fig_s2,
       width = 240, height = 170, units = "mm", dpi = 600, bg = "white")

# ------------------------------------------------------------------------------
# 11. ECOLOGICAL GROUP CONTRIBUTIONS TO RICHNESS, DOMINANCE & RUE (FIGURE S7)
# ------------------------------------------------------------------------------
taxa_df <- readxl::read_excel(data_path("Loire_BAE_taxa_classification_aa.xlsx"))

env_eg <- env %>%
  dplyr::filter(!is.na(code), month %in% 3:10, !is.na(chl_uncorr), !is.na(tp), !is.na(tn)) %>%
  dplyr::distinct(code, .keep_all = TRUE) %>%
  dplyr::mutate(
    code_chr  = as.character(as.integer(code)),
    station   = factor(stat),
    year_f    = factor(year),
    section   = factor(dplyr::case_when(stat <= 8 ~ "Upper", stat <= 16 ~ "Middle", TRUE ~ "Lower"),
                       levels = c("Upper", "Middle", "Lower")),
    ln_rue_tp = log(chl_uncorr / (tp * 1000)),
    ln_rue_tn = log(chl_uncorr / (tn * 1000))
  ) %>%
  dplyr::filter(code_chr %in% rownames(com))

sp_cols     <- intersect(taxa_df$code, colnames(com))
com_eg      <- as.matrix(com[env_eg$code_chr, sp_cols, drop = FALSE])
grp_lookup  <- stats::setNames(taxa_df$`Ecological group`, taxa_df$code)[sp_cols]
name_lookup <- stats::setNames(taxa_df$taxa, taxa_df$code)[sp_cols]

tot_abu_eg <- rowSums(com_eg, na.rm = TRUE)
dom_idx_eg <- max.col(com_eg, ties.method = "first")

env_eg$S         <- rowSums(com_eg > 0, na.rm = TRUE)
env_eg$d_bp      <- apply(com_eg, 1, max, na.rm = TRUE) / tot_abu_eg
env_eg$dom_taxon <- unname(name_lookup[dom_idx_eg])
env_eg$dom_group <- factor(
  unname(grp_lookup[dom_idx_eg]),
  levels = c("Planktic diatoms", "Meroplanktic greens", "Benthic diatoms",
             "Limnophilic cyanobacteria", "Other / outside requested groups")
)

# REML GAM testing dominant-group identity effect on RUE
fit_dom_gam <- function(resp) {
  m  <- mgcv::gam(stats::as.formula(paste(resp, "~ dom_group + year_f + s(month, k=6) + s(station, bs='re')")),
                  data = env_eg, method = "REML")
  sm <- summary(m)
  av <- stats::anova(m)$pTerms.table["dom_group", ]
  pt <- as.data.frame(sm$p.table[grep("^dom_group", rownames(sm$p.table)), , drop = FALSE])
  pt$Contrast  <- gsub("^dom_group", "vs. Planktic diatoms: ", rownames(pt))
  pt$Response  <- resp
  pt$Overall_F <- round(av["F"], 2)
  pt$Overall_p <- ifelse(av["p-value"] < 0.001, "<0.001", sprintf("%.4f", av["p-value"]))
  pt
}

dom_gam_tab <- dplyr::bind_rows(fit_dom_gam("ln_rue_tp"), fit_dom_gam("ln_rue_tn"))
cat("\n--- DOMINANT ECOLOGICAL GROUP GAM SUMMARY ---\n")
print(dom_gam_tab, row.names = FALSE)
write.csv(dom_gam_tab, tab_path("Table_Aux_Ecological_Groups_GAM.csv"), row.names = FALSE)

# Longitudinal shares & RUE by dominant ecological group (Figure S7)
focal_grps <- c("Benthic diatoms", "Planktic diatoms", "Limnophilic cyanobacteria", "Meroplanktic greens")
grp_long <- dplyr::bind_rows(lapply(focal_grps, function(g) {
  cols_g <- sp_cols[grp_lookup == g]
  tibble::tibble(
    rkm      = env_eg$rkm,
    station  = env_eg$station,
    Group    = g,
    Rich_pct = rowSums(com_eg[, cols_g, drop = FALSE] > 0) / env_eg$S * 100,
    Abu_pct  = rowSums(com_eg[, cols_g, drop = FALSE]) / tot_abu_eg * 100,
    Is_Dom   = as.numeric(env_eg$dom_group == g) * 100
  )
})) %>%
  dplyr::group_by(rkm, Group) %>%
  dplyr::summarise(
    Rich_pct = mean(Rich_pct, na.rm = TRUE),
    Abu_pct  = mean(Abu_pct,  na.rm = TRUE),
    Dom_pct  = mean(Is_Dom,   na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  tidyr::pivot_longer(c(Rich_pct, Abu_pct, Dom_pct), names_to = "Metric", values_to = "Pct") %>%
  dplyr::mutate(
    Metric = factor(Metric,
                    levels = c("Rich_pct", "Abu_pct", "Dom_pct"),
                    labels = c("Share of local richness (%)",
                               "Share of total abundance (%)",
                               "Dominance frequency (%)")),
    Group  = factor(Group, levels = focal_grps)
  )

pal_eg <- c(
  "Benthic diatoms"           = "#E69F00",
  "Planktic diatoms"          = "#0072B2",
  "Limnophilic cyanobacteria" = "#D55E00",
  "Meroplanktic greens"       = "#009E73"
)

p_eg_A <- ggplot(grp_long, aes(x = rkm, y = Pct, colour = Group)) +
  geom_vline(xintercept = c(160, 240), linetype = "dashed", colour = "grey55", linewidth = 0.5) +
  geom_point(size = 1.4, alpha = 0.65) +
  geom_smooth(method = "loess", span = 0.65, se = FALSE, linewidth = 0.9) +
  facet_wrap(~ Metric, ncol = 3, scales = "free_y") +
  scale_colour_manual(values = pal_eg, name = "Ecological group") +
  labs(x = "Distance from source (km)", y = "Contribution (%)",
       title = "A. Longitudinal contributions of major ecological groups") +
  theme_bw(base_size = 9.5) +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 10))

p_eg_B_df <- env_eg %>%
  dplyr::filter(dom_group %in% focal_grps) %>%
  dplyr::mutate(dom_group = factor(dom_group, levels = focal_grps)) %>%
  tidyr::pivot_longer(c(ln_rue_tp, ln_rue_tn), names_to = "RUE_type", values_to = "RUE_val") %>%
  dplyr::mutate(RUE_type = factor(RUE_type, levels = c("ln_rue_tp", "ln_rue_tn"),
                                  labels = c("ln(RUE_TP)", "ln(RUE_TN)")))

p_eg_B <- ggplot(p_eg_B_df, aes(x = dom_group, y = RUE_val, fill = dom_group)) +
  geom_boxplot(alpha = 0.65, width = 0.55, outlier.size = 0.9) +
  facet_wrap(~ RUE_type, ncol = 2, scales = "free_y") +
  scale_fill_manual(values = pal_eg, guide = "none") +
  labs(x = "Dominant ecological group (Berger-Parker taxon)", y = "Ecosystem functioning",
       title = "B. Phytoplankton RUE stratified by dominant ecological group") +
  theme_bw(base_size = 9.5) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 20, hjust = 1),
        plot.title = element_text(face = "bold", size = 10))

fig_s7 <- p_eg_A / p_eg_B + plot_layout(heights = c(1.15, 1.0))
ggsave(fig_path("Figure_S7_Ecological_Groups.png"), fig_s7,
       width = 190, height = 165, units = "mm", dpi = 600, bg = "white")

# ------------------------------------------------------------------------------
# 12. SESSION INFO FOR REPRODUCIBILITY
# ------------------------------------------------------------------------------
utils::capture.output(utils::sessionInfo(), file = file.path("outputs", "session_info.txt"))
utils::sessionInfo()