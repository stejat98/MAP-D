# =============================================================================
# plots.R  ---  plotting helpers for the MAP-D app (revision, December 2026)
# Every function takes the tables in data/mapd.rds and returns a plotly object.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(plotly); library(stringr)
})

# ---- palette (Okabe-Ito, colorblind safe) -----------------------------------
HALLMARK_COL <- c("BMI" = "#E69F00", "HbA1c" = "#0072B2", "TG/HDL" = "#009E73")
GROUP_COL    <- c("Normoglycemia" = "#56B4E9", "Prediabetes" = "#E69F00",
                  "Later T2D" = "#D55E00")
DIR_COL      <- c("Opposite direction" = "#0072B2", "Same direction" = "#D55E00",
                  "Below threshold" = "#C9CED6")
HR_COL       <- c("Higher risk (HR > 1)" = "#D55E00", "Lower risk (HR < 1)" = "#0072B2",
                  "FDR ≥ 0.05" = "#C9CED6")
MR_COL       <- c("Bonferroni" = "#CC79A7", "FDR < 0.05" = "#E69F00",
                  "FDR ≥ 0.05" = "#C9CED6")

theme_mapd <- function(base = 13) {
  theme_minimal(base_size = base) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"),
          legend.position = "bottom", legend.title = element_blank())
}
neglog10 <- function(p) -log10(pmax(p, 1e-300))
empty_plot <- function(msg = "No data for this selection") {
  plotly_empty(type = "scatter", mode = "markers") %>%
    layout(annotations = list(text = msg, showarrow = FALSE, font = list(size = 15)),
           xaxis = list(visible = FALSE), yaxis = list(visible = FALSE))
}
as_plotly <- function(p, height = NULL, tooltip = "text") {
  ggplotly(p, tooltip = tooltip, height = height) %>%
    layout(legend = list(orientation = "h", x = 0, y = 1.02, yanchor = "bottom",
                         title = list(text = "")),
           margin = list(t = 60)) %>%
    config(displaylogo = FALSE,
           modeBarButtonsToRemove = c("lasso2d", "select2d", "autoScale2d"))
}
fmt_p <- function(p) formatC(p, format = "e", digits = 1)

# =============================================================================
# Atlas
# =============================================================================
plot_atlas_volcano <- function(atlas, hallmark, group, bonf, label_n = 12) {
  d <- atlas %>% filter(Hallmark == hallmark, Group == group) %>%
    mutate(y = neglog10(p),
           cls = ifelse(Bonferroni, ifelse(beta > 0, "Higher with hallmark",
                                           "Lower with hallmark"), "Below Bonferroni"),
           text = sprintf("<b>%s</b><br>beta = %.3f per pooled SD<br>p = %s<br>n = %s",
                          Gene, beta, fmt_p(p), format(n, big.mark = ",")))
  if (!nrow(d)) return(empty_plot())
  lab <- d %>% filter(Bonferroni) %>% arrange(p) %>% head(label_n)
  p <- ggplot(d, aes(beta, y, colour = cls, text = text)) +
    geom_point(size = 1.3, alpha = 0.7) +
    geom_hline(yintercept = -log10(bonf), linetype = "dashed", colour = "grey40") +
    geom_text(data = lab, aes(label = Gene), size = 3, vjust = -0.8,
              colour = "grey15", show.legend = FALSE) +
    scale_colour_manual(values = c("Higher with hallmark" = "#D55E00",
                                   "Lower with hallmark" = "#0072B2",
                                   "Below Bonferroni" = "#C9CED6")) +
    labs(x = sprintf("Protein difference per pooled SD of %s (beta)", hallmark),
         y = "-log10 p") +
    theme_mapd()
  as_plotly(p, height = 520)
}

plot_group_correlation <- function(profile_corr, hallmark) {
  d <- profile_corr %>% filter(h1 == hallmark, h2 == hallmark)
  if (!nrow(d)) return(empty_plot())
  full <- bind_rows(d %>% transmute(a = g1, b = g2, r = noise_corrected_r, obs = observed_r),
                    d %>% transmute(a = g2, b = g1, r = noise_corrected_r, obs = observed_r)) %>%
    distinct(a, b, .keep_all = TRUE) %>%
    mutate(text = sprintf("%s vs %s<br>disattenuated r = %.2f<br>observed r = %.2f",
                          a, b, r, obs))
  p <- ggplot(full, aes(a, b, fill = r, text = text)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", r)), size = 4.5) +
    scale_fill_gradient(low = "#F2F6FB", high = "#0072B2", limits = c(0, 1)) +
    labs(x = NULL, y = NULL, fill = "r") + theme_mapd() +
    theme(legend.position = "right")
  as_plotly(p, height = 360)
}

plot_hallmark_correlation <- function(within_corr, group) {
  d <- within_corr %>% filter(Group == group) %>%
    mutate(text = sprintf("%s vs %s<br>r = %.2f", h1, h2, r))
  if (!nrow(d)) return(empty_plot())
  p <- ggplot(d, aes(h1, h2, fill = r, text = text)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", r)), size = 4.5) +
    scale_fill_gradient2(low = "#D55E00", mid = "white", high = "#0072B2",
                         limits = c(-1, 1)) +
    labs(x = NULL, y = NULL) + theme_mapd() + theme(legend.position = "right")
  as_plotly(p, height = 360)
}

# =============================================================================
# Semaglutide trials (UK Biobank vs STEP)
# =============================================================================
plot_step_scatter <- function(step_d) {
  d <- step_d %>%
    mutate(cls = case_when(ukb_sig & trial_nominal & direction == "opposite-direction" ~
                             "Opposite direction",
                           ukb_sig & trial_nominal & direction == "same-direction" ~
                             "Same direction",
                           TRUE ~ "Below threshold"),
           cls = factor(cls, levels = names(DIR_COL)),
           text = sprintf("<b>%s</b><br>UK Biobank beta = %.3f (p = %s)<br>STEP beta = %.3f (p = %s)",
                          Gene, ukb_beta, fmt_p(ukb_p), step_beta, fmt_p(step_p))) %>%
    arrange(desc(cls))
  if (!nrow(d)) return(empty_plot())
  p <- ggplot(d, aes(ukb_beta, step_beta, colour = cls, text = text)) +
    geom_hline(yintercept = 0, colour = "grey70") +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(size = 1.5, alpha = 0.75) +
    scale_colour_manual(values = DIR_COL, drop = FALSE) +
    labs(x = "UK Biobank: protein difference per pooled SD of hallmark",
         y = "STEP: semaglutide vs placebo change (SomaScan)") +
    theme_mapd()
  as_plotly(p, height = 520)
}

plot_tiers <- function(f) {
  if (!nrow(f)) return(empty_plot())
  d <- tibble(
    step = c("UK Biobank, Bonferroni", "+ semaglutide p < 0.05",
             "Opposite direction", "Same direction", "Tested in MR",
             "Exploratory tier", "Stronger tier"),
    n = c(f$ukb_bonf, f$plus_trial_nominal, f$opposite_nominal, f$same_nominal,
          f$mr_tested, f$mr_nominal_concordant, f$mr_fdr_concordant_trial_fdr)) %>%
    mutate(step = factor(step, levels = rev(step)), text = paste0(step, ": ", n))
  p <- ggplot(d, aes(n, step, text = text)) +
    geom_col(fill = "#0072B2", width = 0.65) +
    geom_text(aes(label = n), hjust = -0.2, size = 4) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = "Proteins", y = NULL) + theme_mapd()
  as_plotly(p, height = 380)
}

# =============================================================================
# Mendelian randomization
# =============================================================================
mr_class <- function(Bonferroni, FDR) factor(
  ifelse(Bonferroni %in% TRUE, "Bonferroni", ifelse(FDR < 0.05, "FDR < 0.05", "FDR ≥ 0.05")),
  levels = names(MR_COL))

plot_mr_volcano <- function(mr, xlab) {
  if (!nrow(mr)) return(empty_plot())
  d <- mr %>% mutate(cls = mr_class(Bonferroni, FDR), y = neglog10(p),
                     text = sprintf("<b>%s</b><br>beta = %.3f (SE %.3f)<br>p = %s<br>FDR = %.2g",
                                    Gene, beta, se, fmt_p(p), FDR)) %>% arrange(desc(cls))
  lab <- d %>% filter(cls == "Bonferroni") %>% arrange(p) %>% head(12)
  p <- ggplot(d, aes(beta, y, colour = cls, text = text)) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(size = 1.6, alpha = 0.8) +
    geom_text(data = lab, aes(label = Gene), size = 3, vjust = -0.8,
              colour = "grey15", show.legend = FALSE) +
    scale_colour_manual(values = MR_COL, drop = FALSE) +
    labs(x = xlab, y = "-log10 p") + theme_mapd()
  as_plotly(p, height = 440)
}

# =============================================================================
# Incident CAD
# =============================================================================
plot_cad_volcano <- function(cad, model, label_n = 12) {
  d <- cad %>% filter(.data$model == !!model) %>%
    mutate(cls = factor(ifelse(!Sig %in% TRUE, "FDR ≥ 0.05",
                               ifelse(HR > 1, "Higher risk (HR > 1)", "Lower risk (HR < 1)")),
                        levels = names(HR_COL)),
           y = neglog10(p),
           text = sprintf("<b>%s</b><br>HR = %.2f (%.2f-%.2f) per SD<br>p = %s, FDR = %.2g<br>%s events / %s",
                          Gene, HR, HR_lo, HR_hi, fmt_p(p), FDR,
                          format(events, big.mark = ","), format(n, big.mark = ","))) %>%
    arrange(desc(cls))
  if (!nrow(d)) return(empty_plot())
  lab <- d %>% filter(Sig %in% TRUE) %>% arrange(p) %>% head(label_n)
  p <- ggplot(d, aes(log2(HR), y, colour = cls, text = text)) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(size = 1.5, alpha = 0.8) +
    geom_text(data = lab, aes(label = Gene), size = 3, vjust = -0.8,
              colour = "grey15", show.legend = FALSE) +
    scale_colour_manual(values = HR_COL, drop = FALSE) +
    labs(x = "log2 hazard ratio per SD of protein", y = "-log10 p") + theme_mapd()
  as_plotly(p, height = 500)
}

plot_c3_c4 <- function(c3c4) {
  if (!nrow(c3c4)) return(empty_plot())
  d <- c3c4 %>% mutate(text = sprintf("<b>%s</b><br>HR C3 = %.2f<br>HR C4 = %.2f<br>FDR C4 = %.2g",
                                      Gene, HR_C3, HR_C4, FDR_C4))
  p <- ggplot(d, aes(HR_C3, HR_C4, colour = c4_class, text = text)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = "dashed") +
    geom_hline(yintercept = 1, colour = "grey80") + geom_vline(xintercept = 1, colour = "grey80") +
    geom_point(size = 1.8, alpha = 0.8) +
    scale_colour_manual(values = c("robust to C4" = "#009E73", "attenuated in C4" = "#C9CED6")) +
    scale_x_log10() + scale_y_log10() +
    labs(x = "HR per SD, model C3 (primary)", y = "HR per SD, model C4 (+ clinical risk factors)") +
    theme_mapd()
  as_plotly(p, height = 460)
}

plot_cad_models <- function(cad_gene) {
  if (!nrow(cad_gene)) return(empty_plot("Not in the incident CAD analysis"))
  d <- cad_gene %>% mutate(text = sprintf("%s: HR = %.2f (%.2f-%.2f), FDR = %.2g",
                                          model, HR, HR_lo, HR_hi, FDR),
                           model = factor(model, levels = rev(c("C1", "C2", "C3", "C4"))))
  p <- ggplot(d, aes(HR, model, text = text)) +
    geom_vline(xintercept = 1, colour = "grey60") +
    geom_errorbarh(aes(xmin = HR_lo, xmax = HR_hi), height = 0.2, colour = "#12263a") +
    geom_point(aes(colour = ifelse(Sig %in% TRUE, "FDR < 0.05", "FDR ≥ 0.05")), size = 3) +
    scale_colour_manual(values = c("FDR < 0.05" = "#D55E00", "FDR ≥ 0.05" = "#8C96A3")) +
    scale_x_log10() + labs(x = "Hazard ratio per SD (log scale)", y = NULL) + theme_mapd()
  as_plotly(p, height = 300)
}

# =============================================================================
# Protein explorer: atlas estimates across hallmarks and groups
# =============================================================================
plot_protein_atlas <- function(atlas_gene) {
  if (!nrow(atlas_gene)) return(empty_plot())
  d <- atlas_gene %>% mutate(lo = beta - 1.96 * se, hi = beta + 1.96 * se,
                             text = sprintf("%s, %s<br>beta = %.3f (%.3f to %.3f)<br>p = %s",
                                            Hallmark, Group, beta, lo, hi, fmt_p(p)),
                             Group = factor(Group, levels = rev(levels(Group))))
  p <- ggplot(d, aes(beta, Group, colour = Group, text = text)) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25) +
    geom_point(aes(shape = Bonferroni), size = 3) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1)) +
    scale_colour_manual(values = GROUP_COL) +
    facet_wrap(~Hallmark, nrow = 1, scales = "free_x") +
    labs(x = "Protein difference per pooled SD of hallmark", y = NULL) + theme_mapd() +
    theme(legend.position = "none", panel.spacing.x = unit(1.5, "lines"))
  as_plotly(p, height = 300) %>% layout(showlegend = FALSE, margin = list(t = 40, b = 60))
}

# =============================================================================
# GTEx tissue enrichment
# =============================================================================
plot_gtex <- function(gtex, set_name, top = 15) {
  d <- gtex %>% filter(set == set_name) %>% arrange(p) %>% head(top) %>%
    mutate(organ = str_replace_all(organ, "_", " "),
           organ = factor(organ, levels = rev(organ)),
           sig = ifelse(FDR < 0.05, "FDR < 0.05", "FDR ≥ 0.05"),
           text = sprintf("%s<br>fold = %.2f, overlap = %d<br>p = %s, FDR = %.2g",
                          organ, fold, overlap, fmt_p(p), FDR))
  if (!nrow(d)) return(empty_plot())
  p <- ggplot(d, aes(fold, organ, fill = sig, text = text)) +
    geom_col(width = 0.7) + geom_vline(xintercept = 1, colour = "grey50") +
    scale_fill_manual(values = c("FDR < 0.05" = "#0072B2", "FDR ≥ 0.05" = "#C9CED6")) +
    labs(x = "Fold enrichment of tissue-enriched genes", y = NULL) + theme_mapd()
  as_plotly(p, height = 460)
}
