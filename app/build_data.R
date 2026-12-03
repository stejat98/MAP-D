# =============================================================================
# build_data.R  ---  MAP-D Shiny app data builder (revision, December 2026)
#
# Reads Data_S1.xlsx (the revised manuscript supplementary workbook, the single
# source of truth) and writes one fast-loading named list: data/mapd.rds
#
# Run once at build time:   Rscript build_data.R
# The app (app.R) reads only data/mapd.rds.
#
# Each Data S1 sheet holds one or more tables. Every table starts with a
# "Source: ..." row, then a header row, then data; tables are separated by a
# blank row. read_block(sheet, k) returns the k-th table of a sheet.
#
# The submission version of this app (SUPP_TABLE_1_05_20_2026.xlsx) is kept at
# git tag app-submission-v1.
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

XLSX <- "Data_S1.xlsx"
OUT  <- "data/mapd.rds"
if (!dir.exists("data")) dir.create("data")
message("Reading workbook: ", XLSX)

# ---- block reader -----------------------------------------------------------
sheet_cache <- list()
raw_sheet <- function(sheet) {
  if (is.null(sheet_cache[[sheet]]))
    sheet_cache[[sheet]] <<- suppressMessages(
      read_excel(XLSX, sheet = sheet, col_names = FALSE, col_types = "text"))
  sheet_cache[[sheet]]
}
read_block <- function(sheet, k = 1) {
  d <- raw_sheet(sheet)
  src <- which(grepl("^Source:", d[[1]]))
  stopifnot(length(src) >= k)
  hdr <- src[k] + 1
  end <- if (k < length(src)) src[k + 1] - 1 else nrow(d)
  body <- d[(hdr + 1):end, , drop = FALSE]
  keep <- !apply(body, 1, function(r) all(is.na(r)))
  body <- body[keep, , drop = FALSE]
  nm <- as.character(unlist(d[hdr, ]))
  cols <- which(!is.na(nm) & nm != "")
  body <- body[, cols, drop = FALSE]
  names(body) <- nm[cols]
  # convert columns that are entirely numeric text
  body[] <- lapply(body, function(x) {
    y <- suppressWarnings(as.numeric(x))
    if (all(is.na(x) | !is.na(y))) y else x
  })
  as_tibble(body)
}
as_lgl <- function(x) toupper(as.character(x)) %in% c("TRUE", "YES")

# ---- naming -----------------------------------------------------------------
HALLMARKS <- c("BMI", "HbA1c", "TG/HDL")
GROUPS    <- c("Normoglycemia", "Prediabetes", "Later T2D")
canon_hallmark <- function(x) dplyr::case_when(
  x %in% c("TRIG_HDL_RATIO", "TG/HDL-C Ratio", "TG/HDL ratio", "TG_HDL") ~ "TG/HDL",
  TRUE ~ as.character(x))
canon_group <- function(x) factor(dplyr::recode(as.character(x),
  Normo = "Normoglycemia", PD = "Prediabetes", T2D = "Later T2D"), levels = GROUPS)
BONF_ATLAS <- 0.05 / 26307   # 2,923 proteins x 3 hallmarks x 3 groups

# =============================================================================
# 1. Atlas: H-P estimates per pooled SD (S5) and heterogeneity (S7)
# =============================================================================
atlas <- read_block("S5_atlas_pooled_SD") %>%
  transmute(Protein, Gene = gene, Hallmark = canon_hallmark(Phenotype),
            Group = canon_group(Stratum), beta = estimate, se = std.error,
            p = p.value, n, Bonferroni = !is.na(p.value) & p.value < BONF_ATLAS)

het <- read_block("S7_heterogeneity") %>%
  transmute(Protein, Gene = gene, Hallmark = canon_hallmark(Phenotype),
            Q, Q_p, Q_FDR, I2, tau2, pattern)
het_summary <- read_block("S8_heterogeneity_summary", 1) %>%
  mutate(Hallmark = canon_hallmark(Phenotype))
het_pattern <- read_block("S8_heterogeneity_summary", 2) %>%
  mutate(Hallmark = canon_hallmark(Phenotype))

# between-group profile correlations, corrected for estimation noise (S11, block 2)
profile_corr <- read_block("S11_profile_correlations", 2) %>%
  mutate(across(c(h1, h2), canon_hallmark),
         g1 = canon_group(g1), g2 = canon_group(g2))
# within-group cross-hallmark Pearson correlations (pooled-SD scale)
within_corr <- read_block("S11_profile_correlations", 1) %>%
  filter(method == "pearson", grepl("pooled", label)) %>%
  separate(V1, c("g1", "h1"), sep = "_", extra = "merge") %>%
  separate(V2, c("g2", "h2"), sep = "_", extra = "merge") %>%
  filter(g1 == g2) %>%
  transmute(Group = canon_group(g1), h1 = canon_hallmark(h1),
            h2 = canon_hallmark(h2), r = N)

# =============================================================================
# 2. UK Biobank vs STEP (S18), funnel / evidence tiers (S19), adjusted (S20)
# =============================================================================
step <- read_block("S18_UKB_vs_STEP") %>%
  transmute(Hallmark = canon_hallmark(Phenotype), Group = canon_group(Stratum),
            trial, estimand, Gene = code, Protein, ukb_beta = estimate, ukb_p = p.value,
            ukb_sig = as_lgl(ukb_sig), step_beta, step_se, step_p, step_fdr,
            trial_nominal = as_lgl(trial_nominal), trial_fdr = as_lgl(trial_fdr),
            direction, mr_beta, mr_p, mr_fdr, mr_tested = as_lgl(mr_tested),
            mr_nominal_concordant = as_lgl(mr_nominal_concordant),
            mr_fdr_concordant = as_lgl(mr_fdr_concordant), mr_version) %>%
  filter(mr_version == "ldclump_r2_0.001")

funnel <- read_block("S19_funnel") %>%
  mutate(Hallmark = canon_hallmark(Phenotype), Group = canon_group(Stratum))

step_adj <- read_block("S20_STEP_weight_adjusted", 1) %>%
  transmute(Hallmark = canon_hallmark(Phenotype), Group = canon_group(Stratum), trial,
            Gene = code, step_beta_overall, step_beta_adjusted = step_beta_weight_blocked,
            step_p_overall, step_p_adjusted = step_p_weight_blocked)

platform <- read_block("S21_platform_agreement", 1) %>%
  mutate(Hallmark = canon_hallmark(Phenotype), Group = canon_group(Stratum))

# designated contrasts in the manuscript (Methods)
DESIGNATED <- tibble::tribble(
  ~Hallmark, ~Group,          ~trial,
  "BMI",     "Normoglycemia", "STEP1",
  "BMI",     "Prediabetes",   "STEP1",
  "HbA1c",   "Later T2D",     "STEP2",
  "TG/HDL",  "Normoglycemia", "STEP1",
  "TG/HDL",  "Normoglycemia", "STEP2") %>%
  mutate(Group = factor(Group, levels = GROUPS))

# =============================================================================
# 3. Mendelian randomization (S22-S28)
# =============================================================================
mr_denoms <- read_block("S22_MR_denominators")
mr_ph <- read_block("S23_MR_forward", 1) %>%           # protein -> hallmark
  transmute(Gene = Protein, Hallmark = canon_hallmark(Phenotype), instrument,
            F = min_F, beta = Beta, se = SE, p = P, FDR,
            Bonferroni = as_lgl(Bonferroni),
            steiger_ok = as_lgl(steiger_correct_direction))
mr_hp <- read_block("S24_MR_reverse") %>%              # hallmark -> protein
  transmute(Gene = Protein, Hallmark = canon_hallmark(set), n_instruments = n_harmonized,
            beta = IVW_Beta, se = IVW_SE, p = IVW_P, FDR,
            Bonferroni = as_lgl(Bonferroni), egger_int_p = Egger_Intercept_P,
            wm_beta = WM_Beta, wm_p = WM_P, steiger_ok = as_lgl(steiger_correct_direction))
hba1c_sets <- read_block("S26_HbA1c_instruments", 2)
hba1c_mr   <- read_block("S26_HbA1c_instruments", 3) %>%
  transmute(Gene = Protein, set, n_instruments = n_harmonized, beta = IVW_Beta,
            se = IVW_SE, p = IVW_P, FDR = IVW_FDR, Bonferroni = as_lgl(IVW_Bonf))
coloc <- bind_rows(read_block("S27_colocalization", 1), read_block("S27_colocalization", 2)) %>%
  transmute(Gene = Protein, Hallmark = canon_hallmark(Phenotype), nsnps,
            PP.H3, PP.H4, top_snp_H4, coloc_call) %>%
  distinct(Gene, Hallmark, .keep_all = TRUE)
architecture <- read_block("S28_architecture", 1) %>%
  mutate(Hallmark = canon_hallmark(Phenotype))

# =============================================================================
# 4. Incident CAD (S29-S31) and DrugBank (S32)
# =============================================================================
cad_all <- read_block("S29_CAD_models") %>%
  transmute(Protein = Exposure, Gene = gene, model, n, events,
            logHR = logHR_or_logOR, se, p, FDR, HR = ratio)
CAD_MODELS <- c("C1", "C2", "C3", "C4")
cad <- cad_all %>% filter(model %in% CAD_MODELS) %>%
  mutate(HR_lo = exp(logHR - 1.96 * se), HR_hi = exp(logHR + 1.96 * se),
         Sig = FDR < 0.05)
cad_direction <- read_block("S30_CAD_direction") %>%
  mutate(Hallmark = canon_hallmark(Phenotype), Group = canon_group(Stratum))
cad_c3c4 <- read_block("S31_CAD_C3_vs_C4", 1) %>%
  transmute(Protein = Exposure, Gene = code, HR_C3 = exp(logHR_or_logOR_C3),
            HR_C4 = exp(logHR_or_logOR_C4), FDR_C3, FDR_C4, attenuation_pct, c4_class)

drug_summary <- read_block("S32_DrugBank", 1)
drugbank <- read_block("S32_DrugBank", 2) %>%
  transmute(Gene = code, model, HR, FDR, needed, DrugBank = primary_id, Drug = drug,
            known_action, action = act)

# =============================================================================
# 5. GTEx tissue enrichment (S34) and protein names (S17)
# =============================================================================
gtex <- read_block("S34_GTEx") %>%
  transmute(set, organ, n_set, overlap, fold, p, FDR, genes)
gtex_gene <- gtex %>% filter(FDR < 0.05) %>%
  separate_rows(genes, sep = ";") %>% distinct(Gene = genes, organ)
names_map <- read_block("S17_Olink_SomaScan_map") %>%
  transmute(Gene = UKB_GeneSymbol, Name = UKB_ProteinName) %>% distinct(Gene, .keep_all = TRUE)
sample_flow <- read_block("S1_sample_flow")

# =============================================================================
# Summaries and metadata
# =============================================================================
search_index <- sort(unique(atlas$Gene))
cad_tested <- n_distinct(cad$Protein[cad$model == "C3"])
n_c3 <- sum(cad$Sig[cad$model == "C3"], na.rm = TRUE)
n_c4 <- sum(cad$Sig[cad$model == "C4"], na.rm = TRUE)
c3_ids <- cad$Protein[cad$model == "C3" & cad$Sig %in% TRUE]
c4_ids <- cad$Protein[cad$model == "C4" & cad$Sig %in% TRUE]
n_both <- length(intersect(c3_ids, c4_ids))

meta <- list(
  title       = "Metabolic Atlas of the Proteome in Diabetes",
  n_proteins  = n_distinct(atlas$Gene),
  n_participants = 44304,
  hallmarks   = HALLMARKS,
  groups      = GROUPS,
  bonf_atlas  = BONF_ATLAS,
  cad_models  = CAD_MODELS,
  n_cad_tested = cad_tested,
  n_cad_c3    = n_c3,
  n_cad_c3_c4 = n_both,
  built_on    = format(Sys.Date()),
  source_file = XLSX
)

mapd <- list(atlas = atlas, het = het, het_summary = het_summary,
  het_pattern = het_pattern, profile_corr = profile_corr, within_corr = within_corr,
  step = step, step_adj = step_adj, funnel = funnel, platform = platform,
  designated = DESIGNATED, mr_denoms = mr_denoms, mr_ph = mr_ph, mr_hp = mr_hp,
  hba1c_sets = hba1c_sets, hba1c_mr = hba1c_mr, coloc = coloc,
  architecture = architecture, cad = cad, cad_direction = cad_direction,
  cad_c3c4 = cad_c3c4, drug_summary = drug_summary, drugbank = drugbank,
  gtex = gtex, gtex_gene = gtex_gene, names_map = names_map,
  sample_flow = sample_flow, search_index = search_index, meta = meta)

saveRDS(mapd, OUT, compress = "xz")
message("Wrote ", OUT, " (", round(file.size(OUT) / 1e6, 2), " MB)")

# =============================================================================
# Sanity checks against the revised manuscript
# =============================================================================
message("\n---- SANITY CHECKS ----")
chk <- function(label, got, want) {
  message(sprintf("%-55s %s (expect %s)", label, format(got), format(want)))
  stopifnot(identical(as.numeric(got), as.numeric(want)))
}
chk("Proteins in atlas", meta$n_proteins, 2923)
chk("Bonferroni pairs, normoglycemia", sum(atlas$Bonferroni[atlas$Group == "Normoglycemia"]), 5775)
chk("Bonferroni pairs, prediabetes", sum(atlas$Bonferroni[atlas$Group == "Prediabetes"]), 3432)
chk("Bonferroni pairs, later T2D", sum(atlas$Bonferroni[atlas$Group == "Later T2D"]), 1062)
chk("Atlas rows (2,923 x 3 hallmarks x 3 groups)", nrow(atlas), 26307)
chk("CAD proteins tested (C3)", cad_tested, 1008)
chk("CAD FDR < 0.05 under C3", n_c3, 349)
chk("CAD FDR < 0.05 under C3 and C4", n_both, 81)
chk("CAD FDR < 0.05 under C1", sum(cad$Sig[cad$model == "C1"], na.rm = TRUE), 482)
chk("CAD FDR < 0.05 under C2", sum(cad$Sig[cad$model == "C2"], na.rm = TRUE), 427)
a <- architecture
chk("P-H MR Bonferroni, BMI", a$protein_to_hallmark[a$Hallmark == "BMI"], 10)
chk("H-P MR Bonferroni, BMI", a$hallmark_to_protein[a$Hallmark == "BMI"], 184)
chk("P-H MR Bonferroni, HbA1c", a$protein_to_hallmark[a$Hallmark == "HbA1c"], 19)
chk("Glycemic-specific HbA1c instruments",
    hba1c_sets$instruments[hba1c_sets$set == "HbA1c_glycemic"], 53)
chk("Coloc PP.H4 >= 0.8, HbA1c P-H Bonferroni proteins",
    nrow(semi_join(coloc %>% filter(Hallmark == "HbA1c", PP.H4 >= 0.8),
                   mr_ph %>% filter(Hallmark == "HbA1c", Bonferroni), by = c("Gene", "Hallmark"))), 7)
t2 <- funnel %>% filter(Hallmark == "BMI", Group == "Normoglycemia", trial == "STEP1",
                        estimand == "overall", mr_version == "ldclump_r2_0.001")
chk("Table 2, BMI normoglycemia STEP 1: MR tested", t2$mr_tested, 282)
chk("Table 2, BMI normoglycemia STEP 1: exploratory tier", t2$mr_nominal_concordant, 156)
chk("Table 2, BMI normoglycemia STEP 1: stronger tier", t2$mr_fdr_concordant_trial_fdr, 148)
chk("Table 2, BMI normoglycemia STEP 1: opposite (p < 0.05)", t2$opposite_nominal, 473)
message("\nCAD model values in S29: ", paste(sort(unique(cad_all$model)), collapse = ", "))
message("S19 mr_version values: ", paste(unique(funnel$mr_version), collapse = ", "))
message("\nAll sanity checks passed.")
