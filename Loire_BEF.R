# ==============================================================================
# LOIRE RIVER BEF MANUSCRIPT
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. SETUP & LIBRARIES
# ------------------------------------------------------------------------------

# List of required packages
req_packages <- c("mgcv", "vegan", "dplyr", "ggplot2", "patchwork", 
                  "lme4", "lmerTest", "ggeffects", "DHARMa", "mgcViz")

# Install missing packages and load them
for (pkg in req_packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

# Helper function for GAM subset selectors
as_logical_sel <- function(sel, n) {
  if (is.logical(sel)) { stopifnot(length(sel) == n); return(sel) }
  if (is.numeric(sel)) { out <- rep(FALSE, n); out[sel] <- TRUE; return(out) }
  stop("Selectors must be logical or numeric indices.")
}

# ------------------------------------------------------------------------------
# 1. UNIFIED DATA PREPARATION & MERGING
# ------------------------------------------------------------------------------
# Load raw datasets
com  <- read.csv2("Loire_com_zero.csv", header = TRUE, row.names = 1)
biom <- read.csv2("Loire_biom_zero.csv", header = TRUE, row.names = 1)
env  <- read.csv2("Loire_env.csv", header = TRUE)
chem <- read.csv2("loire_3_year_chemistry.csv", header = TRUE)

env$code <- as.numeric(env$code)

# Calculate composite chemistry variables
chem$din_mg <- chem$no3_mg + chem$no2_mg + chem$nh4_mg

# Initialize master dataframe 'r'
r <- data.frame(matrix(nrow = nrow(com), ncol = 0))
row.names(r) <- row.names(com)

# Calculate Biodiversity Metrics
r$totabu  <- rowSums(com)
r$totbiom <- rowSums(biom)
r$S       <- specnumber(com)
r$D       <- diversity(com, index = "simpson")
r$H       <- diversity(com, index = "shannon")
r$J       <- r$H / log(r$S)
r$d       <- 1 - r$J

# Match basic environmental data
mch_env <- match(row.names(com), env$code)
r$rkm      <- env$rkm[mch_env]
r$stat     <- env$stat[mch_env]
r$station  <- factor(env$stat[mch_env])
r$month    <- env$month[mch_env]
r$year     <- env$year[mch_env]
r$chl      <- env$chl_uncorr[mch_env]
r$tp       <- env$tp[mch_env]
r$tn       <- env$tn[mch_env]
r$turb     <- env$turb[mch_env]

# Calculate resource-use efficiency and log transformations
r$rue_tp <- log(r$chl / r$tp)
r$rue_tn <- log(r$chl / r$tn)

# Create matching keys to bring in Chemistry data (DIN, etc.)
chem$match_key <- paste(chem$year, chem$station, chem$month, sep = "_")
r$match_key    <- paste(r$year, r$station, r$month, sep = "_")
mch_chem       <- match(r$match_key, chem$match_key)

r$din         <- chem$din_mg[mch_chem]
r$din_tp      <- log(r$din / r$tp)
r$ln_tn       <- log(chem$tn_mg[mch_chem])
r$ln_tp       <- log(chem$tp_mg[mch_chem])
r$ln_din      <- log(chem$din_mg[mch_chem])
r$ln_srp      <- log(chem$srp_mg[mch_chem])
r$ln_turb     <- log(chem$turbidity[mch_chem])
r$raw_disc    <- chem$discharge[mch_chem]

# Categorical variables for models
r$section <- factor(ifelse(r$stat < 9, "upper", ifelse(r$stat < 17, "middle", "lower")), 
                    levels = c("upper", "middle", "lower"))
r$season  <- factor(ifelse(r$month %in% 3:5, "spring", ifelse(r$month %in% 6:8, "summer", "autumn")), 
                    levels = c("spring", "summer", "autumn"))
r$year_f  <- factor(r$year)
r$month_f <- factor(r$month)

# Filter dataset to valid rows for modeling
r_mod <- subset(r, is.finite(rue_tp) & is.finite(rue_tn) & is.finite(din_tp) & is.finite(rkm))

# ------------------------------------------------------------------------------
# 2. ANOVA SUMMARY TABLE (MAIN RESULTS)
# ------------------------------------------------------------------------------
run_anova_block <- function(data, response, factor_name) {
  form <- as.formula(paste(response, "~", factor_name))
  dat <- data[is.finite(data[[response]]) & !is.na(data[[factor_name]]), ]
  if (nrow(dat) < 3) return(NULL)
  fit <- aov(form, data = dat)
  summary(fit)[[1]][1, "Pr(>F)"]
}

resp_vars <- c("S", "d", "rue_tp", "rue_tn")
results_list <- lapply(resp_vars, function(v) {
  data.frame(
    Response = v,
    Year = run_anova_block(r_mod, v, "year_f"),
    Season = run_anova_block(r_mod, v, "season"),
    Station = run_anova_block(r_mod, v, "station")
  )
})

summary_table <- do.call(rbind, results_list)
fmt_p <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("<0.001***")
  if (p < 0.01)  return(sprintf("%.3f**", p))
  if (p < 0.05)  return(sprintf("%.3f*", p))
  sprintf("%.3f", p)
}
summary_table$Year <- vapply(summary_table$Year, fmt_p, character(1))
summary_table$Season <- vapply(summary_table$Season, fmt_p, character(1))
summary_table$Station <- vapply(summary_table$Station, fmt_p, character(1))
print("--- ANOVA SUMMARY TABLE ---")
print(summary_table, row.names = FALSE)


# ------------------------------------------------------------------------------
# 3. PCA & LONGITUDINAL GRADIENT FIGURE
# ------------------------------------------------------------------------------
env_vars <- c("discharge", "water_temperature", "turbidity", "cond_us", "do_mg", "doc_mg", "din_mg", "tp_mg")
log_vars <- c("discharge", "turbidity", "cond_us", "doc_mg", "din_mg", "tp_mg")

chem_pca <- chem %>% filter(month >= 3, month <= 11) %>% filter(if_all(all_of(env_vars), ~ !is.na(.)))
env_trans <- chem_pca[, env_vars]
env_trans[log_vars] <- lapply(env_trans[log_vars], log1p)

pca <- rda(env_trans, scale = TRUE)
eig <- eigenvals(pca)
variance_explained <- eig / sum(eig) * 100

# Extract scores
pca_scores <- as.data.frame(scores(pca, display = "sites", choices = 1:3, scaling = 1))
names(pca_scores) <- c("Env_PC1", "Env_PC2", "Env_PC3")
chem_pca_scores <- bind_cols(chem_pca, pca_scores)

# Panel A: Biplot
site_scores <- as.data.frame(scores(pca, display = "sites", choices = 1:2, scaling = 2))
site_scores$year <- factor(chem_pca$year)
vectors <- as.data.frame(scores(pca, display = "species", choices = 1:2, scaling = 2))
vectors$variable <- rownames(vectors)
vectors$variable <- recode(vectors$variable, "water_temperature" = "water temperature", "cond_us" = "conductivity",
                           "do_mg" = "DO", "discharge" = "water discharge", "din_mg" = "DIN", "doc_mg" = "DOC", "tp_mg" = "TP")

vectors$vjust_val <- -0.5
vectors$hjust_val <- 0.5
vectors$vjust_val[vectors$variable == "DIN"] <- 1.5
vectors$hjust_val[vectors$variable %in% c("TP", "DOC", "turbidity")] <- -0.2
vectors$vjust_val[vectors$variable %in% c("TP", "DOC", "turbidity")] <- 0.5
vectors$hjust_val[vectors$variable == "water temperature"] <- 0.1
vectors$hjust_val[vectors$variable == "water discharge"] <- 0.9

p_pca <- ggplot(site_scores, aes(x = PC1, y = PC2)) +
  geom_point(aes(colour = year), alpha = 0.65, size = 2) +
  geom_segment(data = vectors, aes(x = 0, y = 0, xend = PC1, yend = PC2), arrow = arrow(length = unit(0.2, "cm"))) +
  geom_text(data = vectors, aes(x = PC1, y = PC2, label = variable, vjust = vjust_val, hjust = hjust_val), size = 3.5, fontface = "bold") +
  scale_color_manual(values = c("2009" = "red", "2010" = "green", "2011" = "blue")) +
  labs(x = paste0("PC1 (", round(variance_explained[1], 1), "%)"), y = paste0("PC2 (", round(variance_explained[2], 1), "%)"), title = "A") +
  theme_classic() + theme(plot.title = element_text(face = "bold", size = 16), legend.position = "none")

# Panel B: PC1 vs Distance
p_dist <- ggplot(chem_pca_scores, aes(x = distancefs, y = Env_PC1)) +
  geom_point(aes(colour = factor(year)), alpha = 0.5, size = 2) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 1.2) +
  scale_color_manual(values = c("2009" = "red", "2010" = "green", "2011" = "blue")) +
  labs(x = "longitudinal distance (km)", y = "environmental PC1 score", title = "B") +
  theme_classic() + theme(plot.title = element_text(face = "bold", size = 16)) + guides(color = "none")

pca_combined <- p_pca + p_dist + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave("FIG_PCA_and_Distance_final.png", plot = pca_combined, width = 25, height = 12, units = "cm", dpi = 300, bg = "white")


# ------------------------------------------------------------------------------
# 4. LINEAR MIXED MODELS (LMM) & FIGURE
# ------------------------------------------------------------------------------
# Merge responses with PCA scores
response_data <- r_mod %>% select(match_key, S, d, rue_tp, rue_tn)
chem_pca_mod <- chem_pca_scores %>% left_join(response_data, by = "match_key") %>%
  mutate(station = factor(station), year = factor(year), 
         PC1_z = as.numeric(scale(Env_PC1)))

m_S      <- lmer(S ~ PC1_z + year + (1 | station), data = chem_pca_mod, REML = TRUE)
m_d      <- lmer(d ~ PC1_z + year + (1 | station), data = chem_pca_mod, REML = TRUE)
m_RUE_TP <- lmer(rue_tp ~ PC1_z + year + (1 | station), data = chem_pca_mod, REML = TRUE)
m_RUE_TN <- lmer(rue_tn ~ PC1_z + year + (1 | station), data = chem_pca_mod, REML = TRUE)

plot_lmer <- function(model, raw_data, y_var, y_label, panel_letter) {
  slope <- summary(model)$coefficients["PC1_z", "Estimate"]
  pval  <- summary(model)$coefficients["PC1_z", "Pr(>|t|)"]
  stat_label <- sprintf("Beta = %.2f\n%s", slope, ifelse(pval < 0.001, "p < 0.001", sprintf("p = %.3f", pval)))
  
  pred <- ggpredict(model, terms = "PC1_z [all]")
  ggplot() +
    geom_point(data = raw_data[!is.na(raw_data[[y_var]]), ], aes(x = PC1_z, y = .data[[y_var]], color = year), alpha = 0.4, size = 1.5) +
    geom_ribbon(data = pred, aes(x = x, ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "black") +
    geom_line(data = pred, aes(x = x, y = predicted), color = "black", linewidth = 1.2, linetype = ifelse(pval < 0.05, "solid", "dashed")) +
    annotate("text", x = Inf, y = Inf, label = stat_label, hjust = 1.1, vjust = 1.4, size = 4, fontface = "italic") +
    labs(x = "environmental PC1", y = y_label, title = panel_letter) +
    scale_color_manual(values = c("2009" = "red", "2010" = "green", "2011" = "blue")) +
    theme_classic() + theme(plot.title = element_text(face = "bold", size = 14), legend.position = "none")
}

lmm_fig <- (plot_lmer(m_S, chem_pca_mod, "S", "taxonomic richness (S)", "A") | 
              plot_lmer(m_d, chem_pca_mod, "d", "community dominance (d)", "B")) / 
  (plot_lmer(m_RUE_TP, chem_pca_mod, "rue_tp", "ln(RUE_TP)", "C") | 
     plot_lmer(m_RUE_TN, chem_pca_mod, "rue_tn", "ln(RUE_TN)", "D")) + 
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

ggsave("FIG_Mixed_Models_PC1_Effects_final.png", plot = lmm_fig, width = 22, height = 18, units = "cm", dpi = 300, bg = "white")


# ------------------------------------------------------------------------------
# 5. BIODIVERSITY-FUNCTIONING GAM SELECTION & FIGURE
# ------------------------------------------------------------------------------
safe_k <- function(x, req = 6, min_k = 3) max(min_k, min(req, length(unique(x[is.finite(x)])) - 1))

fit_rue_candidates <- function(data, response, predictor) {
  dat <- data[complete.cases(data[, c(response, predictor, "rkm", "stat", "section", "month_f", "year_f")]), ]
  k_f <- safe_k(dat[[predictor]])
  k_r <- safe_k(dat$rkm)
  base_form <- "section + s(stat, bs = 're') + ti(month_f, year_f, bs = c('re', 're'))"
  
  models <- list(
    null = gam(as.formula(paste(response, "~", base_form)), data = dat, method = "ML"),
    linear = gam(as.formula(paste(response, "~", predictor, "+", base_form)), data = dat, method = "ML"),
    smooth = gam(as.formula(paste0(response, " ~ s(", predictor, ", k=", k_f, ") + ", base_form)), data = dat, method = "ML")
  )
  aic_tab <- data.frame(model = names(models), AIC = vapply(models, AIC, numeric(1)))
  best <- aic_tab$model[which.min(aic_tab$AIC)]
  list(data = dat, final = update(models[[best]], method = "REML"))
}

rue_mods <- list(
  tp_S = fit_rue_candidates(r_mod, "rue_tp", "S"),
  tn_S = fit_rue_candidates(r_mod, "rue_tn", "S"),
  tp_d = fit_rue_candidates(r_mod, "rue_tp", "d"),
  tn_d = fit_rue_candidates(r_mod, "rue_tn", "d")
)

make_adj_pred <- function(model, data, focal) {
  x_seq <- seq(min(data[[focal]]), max(data[[focal]]), length.out = 200)
  nd <- unique(data[, c("section", "month_f", "year_f")])[1, , drop = FALSE]
  
  do.call(rbind, lapply(x_seq, function(x) {
    nd[[focal]] <- x
    nd$stat <- data$stat[1]
    Xp <- predict(model, newdata = nd, type = "lpmatrix", exclude = "s(stat)")
    fit <- drop(Xp %*% coef(model))
    se <- sqrt(drop(diag(Xp %*% vcov(model, unconditional = TRUE) %*% t(Xp))))
    data.frame(x = x, fit = fit, lower = fit - 1.96 * se, upper = fit + 1.96 * se)
  }))
}

theme_rue <- theme_classic() + theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.65), legend.position = "none")

make_rue_panel <- function(pred, dat, x_var, y_var, xlab, ylab, annot, tag) {
  ggplot() +
    geom_point(data = dat, aes(x = .data[[x_var]], y = .data[[y_var]], color = year_f), alpha = 0.5) +
    geom_ribbon(data = pred, aes(x = x, ymin = lower, ymax = upper), alpha = 0.28) +
    geom_line(data = pred, aes(x = x, y = fit), linewidth = 1) +
    scale_color_manual(values = c("2009" = "red", "2010" = "green", "2011" = "blue")) +
    annotate("text", x = Inf, y = Inf, label = annot, hjust = 1.1, vjust = 1.4, size = 3.5) +
    labs(x = xlab, y = ylab, title = tag) + theme_rue
}

fig_rue <- (
  make_rue_panel(make_adj_pred(rue_mods$tp_S$final, rue_mods$tp_S$data, "S"), rue_mods$tp_S$data, "S", "rue_tp", "taxonomic richness", expression(ln(RUE[TP])), expression(beta == -0.0206), "A") |
    make_rue_panel(make_adj_pred(rue_mods$tn_S$final, rue_mods$tn_S$data, "S"), rue_mods$tn_S$data, "S", "rue_tn", "taxonomic richness", expression(ln(RUE[TN])), expression(beta == -0.0131), "B") ) / (
      make_rue_panel(make_adj_pred(rue_mods$tp_d$final, rue_mods$tp_d$data, "d"), rue_mods$tp_d$data, "d", "rue_tp", "community dominance", expression(ln(RUE[TP])), expression(edf == 3.56), "C") |
        make_rue_panel(make_adj_pred(rue_mods$tn_d$final, rue_mods$tn_d$data, "d"), rue_mods$tn_d$data, "d", "rue_tn", "community dominance", expression(ln(RUE[TN])), expression(edf == 3.45), "D") )

ggsave("RUE_GAMs_final.tiff", plot = fig_rue, width = 7.5, height = 6.5, dpi = 300, compression = "lzw")


# ------------------------------------------------------------------------------
# 6. SPATIAL GAM PLOTS (BASE R)
# ------------------------------------------------------------------------------
col_yr <- c("2009" = "red", "2010" = "green", "2011" = "blue")
vlines <- c(160, 240, 455, 775)

plot_spatial_gam <- function(var, ylab, label, data = r_mod, is_log = FALSE) {
  dat <- data[is.finite(data[[var]]) & is.finite(data$rkm), ]
  plot(dat[[var]] ~ dat$rkm, type = "n", xlab = "distance from source (km)", ylab = ylab, axes = !is_log, xlim = range(dat$rkm))
  if (is_log) { axis(1); axis(2, at = c(0, log(10), log(100), log(1000)), labels = c("1", "10", "100", "1000")); box() }
  
  clip(par("usr")[1], par("usr")[2], par("usr")[3], par("usr")[4])
  for (yr in names(col_yr)) {
    d_yr <- dat[dat$year == yr, ]
    if (nrow(d_yr) < 4) next
    points(d_yr$rkm, d_yr[[var]], pch = 16, col = adjustcolor(col_yr[yr], 0.35))
    
    k_use <- min(max(8, floor(nrow(d_yr)/2)), length(unique(d_yr$rkm))-1)
    g <- gam(as.formula(paste(var, "~ s(rkm, k =", k_use, ", bs='tp')")), data = d_yr, method = "REML")
    nd <- data.frame(rkm = seq(min(d_yr$rkm), max(d_yr$rkm), length.out = 200))
    pr <- predict(g, newdata = nd, se.fit = TRUE)
    lines(nd$rkm, pr$fit, lwd = 2, col = col_yr[yr])
    lines(nd$rkm, pr$fit + 2*pr$se.fit, lty = 2, col = col_yr[yr])
    lines(nd$rkm, pr$fit - 2*pr$se.fit, lty = 2, col = col_yr[yr])
  }
  abline(v = vlines[1:2], lty = 3, lwd = 2, col = "darkgrey")
  abline(v = vlines[3:4], lty = 1, lwd = 2, col = "darkgrey")
  mtext(label, side = 3, line = 1, adj = 0, cex = 1.2, font = 2)
}

# --- 6A: Chl-a, S, d (3-Panel) ---
png("FIG_CHL_S_D_RKM.png", width = 25, height = 15, units = "cm", res = 300, bg = "white")
layout(matrix(c(1,1,1, 2,3,4), nrow = 2, byrow = TRUE), heights = c(1.3, 8))
par(mar = c(0, 0, 1.5, 0)); plot.new(); legend("center", legend = names(col_yr), col = col_yr, lwd = 2, horiz = TRUE, bty = "n")
par(mar = c(4.5, 5, 1.5, 1) + 0.3)
plot_spatial_gam("chl", expression(Chl - a ~ "(" * mg ~ L^{-1} * ")"), "A")
plot_spatial_gam("S", "taxonomic richness (S)", "B")
plot_spatial_gam("d", "community dominance (d)", "C")
dev.off()

# --- 6B: RUE & DIN:TP (3-Panel) ---
png("FIG_GAM_RUE_DIN_TP.png", width = 30, height = 12, units = "cm", res = 300, bg = "white")
layout(matrix(c(1,1,1, 2,3,4), nrow = 2, byrow = TRUE), heights = c(1.3, 8))
par(mar = c(0, 0, 1.5, 0)); plot.new(); legend("center", legend = names(col_yr), col = col_yr, lwd = 2, horiz = TRUE, bty = "n")
par(mar = c(4.5, 5, 1.5, 1) + 0.3)
plot_spatial_gam("rue_tp", "ln(RUE_TP)", "A", is_log = TRUE)
plot_spatial_gam("rue_tn", "ln(RUE_TN)", "B", is_log = TRUE)
plot_spatial_gam("din_tp", "ln(DIN:TP)", "C", is_log = TRUE)
dev.off()

# --- 6C: Chemistry (6-Panel) ---
tiff("FIG_GAM_ENV_6PANEL.tiff", width = 30, height = 22, units = "cm", res = 300, bg = "white", compression = "lzw")
layout(matrix(c(1,1,1, 2,3,4, 5,6,7), nrow = 3, byrow = TRUE), heights = c(1, 4.5, 4.5))
par(mar = c(0, 0, 1.5, 0)); plot.new(); legend("center", legend = names(col_yr), col = col_yr, lwd = 2, horiz = TRUE, bty = "n")
par(mar = c(4.5, 5, 1.5, 1) + 0.3)
plot_spatial_gam("ln_tn", expression(ln(TN) ~ "[ " * mg ~ L^{-1} * " ]"), "A")
plot_spatial_gam("ln_tp", expression(ln(TP) ~ "[ " * mg ~ L^{-1} * " ]"), "B")
plot_spatial_gam("ln_din", expression(ln(DIN) ~ "[ " * mg ~ L^{-1} * " ]"), "C")
plot_spatial_gam("ln_srp", expression(ln(SRP) ~ "[ " * mg ~ L^{-1} * " ]"), "D")
plot_spatial_gam("ln_turb", expression(ln(turbidity) ~ "[ NTU ]"), "E")
plot_spatial_gam("raw_disc", expression(discharge ~ "(" * m^{3} ~ s^{-1} * ")"), "F")
dev.off()
