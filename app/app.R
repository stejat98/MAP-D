# =============================================================================
# MAP-D : Metabolic Atlas of the Proteome in Diabetes
# Interactive companion to "A proteomic atlas links cardiometabolic hallmarks
# across glycemic groups to genetic evidence and semaglutide response"
# (Tangirala, Isaac, Gehad, ... Tierney & Patel).
#
# Sections follow the manuscript: atlas -> semaglutide trials -> genetic evidence
# -> evidence tiers -> incident CAD -> DrugBank -> protein explorer.
#
# Data: data/mapd.rds, built from Data_S1.xlsx by build_data.R.
# The submission version of this app is at git tag app-submission-v1.
# =============================================================================

suppressPackageStartupMessages({
  library(shiny); library(bslib); library(dplyr); library(tidyr)
  library(plotly); library(DT); library(stringr)
})

source("plots.R")
m  <- readRDS("data/mapd.rds")
HM <- m$meta$hallmarks     # BMI, HbA1c, TG/HDL
GR <- m$meta$groups        # Normoglycemia, Prediabetes, Later T2D
GROUP_SHORT <- c(Normoglycemia = "Normo", Prediabetes = "PD", `Later T2D` = "T2D")
TRIAL_LABEL <- c(STEP1 = "STEP 1", STEP2 = "STEP 2")

# designated contrasts (Methods): label -> Hallmark / Group / trial
contrast_label <- function(h, g, t) sprintf("%s in %s vs %s", h, tolower(g), TRIAL_LABEL[t])
CONTRASTS <- m$designated %>%
  mutate(label = contrast_label(Hallmark, as.character(Group), trial))
CONTRAST_CHOICES <- setNames(seq_len(nrow(CONTRASTS)), CONTRASTS$label)

fmt_n <- function(x) format(x, big.mark = ",")
dt <- function(d, page = 10, ...) datatable(d, rownames = FALSE, filter = "top",
  extensions = "Buttons",
  options = list(pageLength = page, scrollX = TRUE, dom = "Bfrtip",
                 buttons = list(list(extend = "csv", text = "Download CSV",
                                     className = "mapd-dl"))), ...)
round_df <- function(d, digits = 3) d %>% mutate(across(where(is.double), ~ signif(.x, digits)))

guide_box <- function(...) div(class = "guide-box", div(...))
hallmark_pick <- function(id, sel = "BMI")
  radioButtons(id, "Hallmark", choices = HM, selected = sel, inline = TRUE)
group_pick <- function(id, sel = "Normoglycemia")
  radioButtons(id, "Glycemic group", choices = GR, selected = sel, inline = TRUE)

# =============================================================================
# THEME
# =============================================================================
theme <- bs_theme(
  version = 5, bg = "#ffffff", fg = "#1c2733",
  primary = "#0072B2", secondary = "#009E73",
  base_font = font_google("Inter"), heading_font = font_google("Inter"),
  "navbar-bg" = "#12263a"
) |>
  bs_add_rules("
    .guide-box{background:#eef4fb;border-left:5px solid #0072B2;border-radius:10px;
      padding:14px 18px;margin:6px 0 20px 0;font-size:0.95rem;color:#2a3b4d;}
    .hero{background:linear-gradient(120deg,#12263a 0%,#0072B2 60%,#009E73 120%);
      color:#fff;padding:34px 40px;border-radius:16px;margin-bottom:22px;}
    .hero h1{font-weight:800;margin:0;font-size:2.1rem;letter-spacing:-.5px;}
    .hero p{opacity:.92;margin:.6rem 0 0 0;max-width:980px;}
    .card{border:none;box-shadow:0 2px 14px rgba(20,40,70,.08);border-radius:14px;}
    .section-note{color:#5a6b7b;font-size:.9rem;}
    .dt-buttons{margin-bottom:8px;}
    .dt-buttons .btn.mapd-dl, .dt-buttons .mapd-dl{background:#fff !important;
      color:#0072B2 !important;border:1px solid #b9d3ea !important;border-radius:6px !important;
      font-size:.82rem;padding:3px 12px;box-shadow:none !important;}
    .dt-buttons .mapd-dl:hover{background:#eef4fb !important;}
  ")

# =============================================================================
# UI
# =============================================================================
ui <- page_navbar(
  title = span(strong("MAP-D"), span(" · Metabolic Atlas of the Proteome in Diabetes",
                                     style = "font-weight:400;opacity:.85;")),
  theme = theme, id = "nav", fillable = FALSE,

  # ---------------------------------------------------------------- OVERVIEW
  nav_panel(
    "Overview", icon = icon("compass"),
    div(class = "hero",
        h1("A proteomic atlas of cardiometabolic hallmarks across glycemic groups"),
        p("MAP-D links 2,923 circulating proteins to three cardiometabolic hallmarks ",
          "(BMI, HbA1c and the triglyceride to HDL cholesterol ratio, TG/HDL) in 44,304 ",
          "UK Biobank participants grouped as normoglycemia, prediabetes and later type 2 ",
          "diabetes. The atlas is compared with protein changes under semaglutide in the ",
          "STEP 1 and STEP 2 trials, with Mendelian randomization and colocalization in ",
          "both directions, and with incident coronary artery disease (CAD).")),
    layout_column_wrap(
      width = 1/4, class = "mb-3",
      value_box("Proteins (Olink)", fmt_n(m$meta$n_proteins), showcase = icon("dna"),
                theme = "primary"),
      value_box("Participants", fmt_n(m$meta$n_participants), showcase = icon("users"),
                theme = "secondary"),
      value_box("Proteins linked to incident CAD (model C3)",
                sprintf("%d of %s", m$meta$n_cad_c3, fmt_n(m$meta$n_cad_tested)),
                showcase = icon("heart-pulse"), theme = "danger"),
      value_box("Also FDR < 0.05 after clinical risk factors (C4)", m$meta$n_cad_c3_c4,
                showcase = icon("shield-heart"), theme = "warning")),
    layout_column_wrap(width = 1/2,
      card(card_header("How the analyses fit together"),
        card_body(tags$ol(
          tags$li(strong("Atlas. "), "Each hallmark is regressed on each protein within each ",
                  "glycemic group, scaled per pooled SD of the hallmark (Bonferroni p < 1.9×10",
                  tags$sup("-6"), ")."),
          tags$li(strong("Semaglutide. "), "Atlas estimates are compared with semaglutide vs placebo ",
                  "protein changes in STEP 1 (n = 1,133) and STEP 2 (n = 395) for five designated contrasts."),
          tags$li(strong("Genetic evidence. "), "Mendelian randomization tests protein → hallmark ",
                  "(cis-pQTL instruments) and hallmark → protein (genome-wide instruments), with ",
                  "colocalization at PP.H4 ≥ 0.8."),
          tags$li(strong("Evidence tiers. "), "Proteins are grouped by agreement across the atlas, ",
                  "semaglutide and MR."),
          tags$li(strong("Incident CAD. "), "Cox models C1 to C4 add glycemic group, BMI and HbA1c, ",
                  "then clinical risk factors."),
          tags$li(strong("DrugBank. "), "CAD-associated proteins are matched to drugs with a ",
                  "known action on the target, as a measure of tractability.")))),
      card(card_header("Glycemic groups"),
        card_body(
          p("Participants were grouped at the baseline visit, when proteins and hallmarks were measured."),
          p(strong("Normoglycemia: "), "HbA1c below 39 mmol/mol (n = 37,646)."),
          p(strong("Prediabetes: "), "HbA1c 39 to 48 mmol/mol (n = 5,567)."),
          p(strong("Later T2D: "), "T2D first diagnosed after baseline (n = 1,091)."),
          p(class = "section-note",
            "Use the tabs above, or open the Protein explorer to see every result for one protein."))))
  ),

  # ---------------------------------------------------------------- ATLAS
  nav_panel(
    "Atlas", icon = icon("chart-column"),
    guide_box("Each point is one protein. The x axis gives the protein difference per pooled ",
              "SD of the hallmark within the chosen group; the dashed line marks Bonferroni ",
              "significance across 26,307 tests."),
    layout_sidebar(
      sidebar = sidebar(width = 290, hallmark_pick("at_h"), group_pick("at_g"),
                        uiOutput("at_counts")),
      card(card_header("Atlas volcano"), plotlyOutput("at_volcano", height = "auto")),
      card(card_header("Bonferroni-significant proteins"), DTOutput("at_table"))),
    layout_column_wrap(width = 1/2,
      card(card_header("Profile similarity between groups (disattenuated r)"),
           card_body(plotlyOutput("at_groupcorr", height = "auto"),
                     p(class = "section-note",
                       "Correlation of protein estimates between groups after correcting for ",
                       "estimation noise (Spearman's correction for attenuation). 1 = identical profiles."))),
      card(card_header("Cross-hallmark correlation within the chosen group (Pearson)"),
           plotlyOutput("at_hmcorr", height = "auto"))),
    card(card_header("Between-group heterogeneity (Cochran's Q)"),
         card_body(p(class = "section-note",
                     "Pattern lists the groups with a Bonferroni-significant estimate ",
                     "(N = normoglycemia, P = prediabetes, T = later T2D)."),
                   DTOutput("at_het")))
  ),

  # ---------------------------------------------------------------- SEMAGLUTIDE
  nav_panel(
    "Semaglutide trials", icon = icon("syringe"),
    guide_box("Atlas estimates (UK Biobank, Olink) against semaglutide vs placebo changes in STEP ",
              "(SomaScan, 2,142 matched proteins). Opposite direction means semaglutide moves the ",
              "protein away from the level associated with a higher hallmark. Colored points pass ",
              "Bonferroni in UK Biobank and p < 0.05 in the trial."),
    layout_sidebar(
      sidebar = sidebar(width = 320,
        selectInput("st_c", "Designated contrast", choices = CONTRAST_CHOICES),
        radioButtons("st_est", "Trial estimate",
                     choices = c("Overall" = "overall",
                                 "Adjusted for weight change" = "weight_blocked")),
        uiOutput("st_counts")),
      card(card_header("UK Biobank vs STEP"), plotlyOutput("st_scatter", height = "auto")),
      card(card_header("Proteins in this contrast"), DTOutput("st_table"))),
    card(card_header("Olink and SomaScan agreement"),
         card_body(p(class = "section-note",
                     "Share of same-direction proteins among proteins with low vs adequate ",
                     "cross-platform agreement, with Fisher's exact test."),
                   DTOutput("st_platform")))
  ),

  # ---------------------------------------------------------------- GENETICS
  nav_panel(
    "Genetic evidence", icon = icon("dna"),
    guide_box("Mendelian randomization in both directions. Protein → hallmark uses the lead ",
              "cis-pQTL from UKB-PPP (349 proteins). Hallmark → protein uses genome-wide ",
              "hallmark instruments with protein outcomes from deCODE (326 proteins)."),
    layout_sidebar(
      sidebar = sidebar(width = 260, hallmark_pick("mr_h"), uiOutput("mr_counts")),
      layout_column_wrap(width = 1/2,
        card(card_header("Protein → hallmark"), plotlyOutput("mr_ph_plot", height = "auto")),
        card(card_header("Hallmark → protein"), plotlyOutput("mr_hp_plot", height = "auto"))),
      card(card_header("MR results for this hallmark"), DTOutput("mr_table"))),
    layout_column_wrap(width = 1/2,
      card(card_header("Bonferroni-significant proteins by MR direction"),
           DTOutput("mr_arch")),
      card(card_header("HbA1c instrument sets"),
           card_body(p(class = "section-note",
                       "Hallmark → protein MR repeated with HbA1c instruments that exclude ",
                       "red blood cell trait associations (nonRBC) or that associate with glucose (glycemic)."),
                     DTOutput("mr_hba1c")))),
    card(card_header("Colocalization (PP.H4 ≥ 0.8 = shared causal variant)"),
         DTOutput("mr_coloc"))
  ),

  # ---------------------------------------------------------------- TIERS
  nav_panel(
    "Evidence tiers", icon = icon("filter"),
    guide_box("Exploratory tier: semaglutide p < 0.05 and MR p < 0.05 with concordant sign. ",
              "Stronger tier: semaglutide FDR < 0.05 and MR FDR < 0.05 with concordant sign. ",
              "MR uses LD-clumped instruments (r² < 0.001)."),
    layout_sidebar(
      sidebar = sidebar(width = 320,
        selectInput("tr_c", "Designated contrast", choices = CONTRAST_CHOICES),
        radioButtons("tr_est", "Trial estimate",
                     choices = c("Overall" = "overall",
                                 "Adjusted for weight change" = "weight_blocked"))),
      card(card_header("Proteins at each step"), plotlyOutput("tr_plot", height = "auto"))),
    card(card_header("All contrasts"), DTOutput("tr_table"))
  ),

  # ---------------------------------------------------------------- CAD
  nav_panel(
    "Incident CAD", icon = icon("heart-pulse"),
    guide_box("Cox models for incident CAD per SD of each protein. C1: age, sex, assessment ",
              "center, fasting time, income and 40 genetic principal components. C2: C1 plus ",
              "baseline glycemic group. C3 (primary): C2 plus BMI and HbA1c. C4: C3 plus smoking, ",
              "systolic blood pressure, LDL cholesterol, lipid-lowering and blood pressure ",
              "medication and eGFR."),
    layout_sidebar(
      sidebar = sidebar(width = 240,
        radioButtons("cad_m", "Model", choices = m$meta$cad_models, selected = "C3"),
        uiOutput("cad_counts")),
      card(card_header("Protein associations with incident CAD"),
           plotlyOutput("cad_volcano", height = "auto")),
      card(card_header("Results for this model"), DTOutput("cad_table"))),
    layout_column_wrap(width = 1/2,
      card(card_header("Proteins at FDR < 0.05 under C3: C3 vs C4"),
           plotlyOutput("cad_c3c4", height = "auto")),
      card(card_header("CAD association by direction of semaglutide response"),
           card_body(p(class = "section-note",
                       "Share of CAD-associated proteins among opposite-direction and ",
                       "same-direction proteins, by model, with Fisher's exact test."),
                     DTOutput("cad_dir"))))
  ),

  # ---------------------------------------------------------------- DRUGBANK
  nav_panel(
    "DrugBank", icon = icon("capsules"),
    guide_box("CAD-associated proteins matched to DrugBank drugs whose known action moves the ",
              "protein in the direction associated with lower CAD risk. These matches describe ",
              "tractability of the targets."),
    layout_sidebar(
      sidebar = sidebar(width = 240,
        radioButtons("db_m", "CAD model", choices = c("C1", "C3", "C4"), selected = "C3")),
      card(card_header("Summary by model"), DTOutput("db_summary")),
      card(card_header("Protein-drug pairs"), DTOutput("db_table")))
  ),

  # ---------------------------------------------------------------- EXPLORER
  nav_panel(
    "Protein explorer", icon = icon("magnifying-glass"),
    layout_sidebar(
      sidebar = sidebar(width = 280,
        selectizeInput("pe_gene", "Protein (gene symbol)", choices = NULL),
        uiOutput("pe_name")),
      card(card_header("Atlas estimates"),
           card_body(plotlyOutput("pe_atlas", height = "auto"),
                     p(class = "section-note",
                       "Points show the estimate with 95% confidence interval. Filled points ",
                       "pass Bonferroni (p < 1.9×10", tags$sup("-6"), "); open points fall below it."))),
      layout_column_wrap(width = 1/2,
        card(card_header("Incident CAD (C1 to C4)"), plotlyOutput("pe_cad", height = "auto")),
        card(card_header("Mendelian randomization and colocalization"), DTOutput("pe_mr"))),
      card(card_header("Semaglutide trials"), DTOutput("pe_step")),
      layout_column_wrap(width = 1/2,
        card(card_header("DrugBank"), DTOutput("pe_drug")),
        card(card_header("Tissue enrichment (GTEx v10, FDR < 0.05)"), uiOutput("pe_gtex"))))
  ),

  # ---------------------------------------------------------------- DATA
  nav_panel(
    "Data & methods", icon = icon("database"),
    layout_column_wrap(width = 1/2,
      card(card_header("Download"),
        card_body(
          p("Every view is computed from Data S1 of the manuscript."),
          downloadButton("dl_atlas", "Atlas estimates (per pooled SD)", class = "btn-primary mb-2"), br(),
          downloadButton("dl_step", "UK Biobank vs STEP", class = "btn-primary mb-2"), br(),
          downloadButton("dl_mr", "Mendelian randomization (both directions)", class = "btn-primary mb-2"), br(),
          downloadButton("dl_cad", "Incident CAD (C1 to C4)", class = "btn-primary mb-2"), br(),
          downloadButton("dl_drug", "DrugBank matches", class = "btn-primary mb-2"), br(),
          downloadButton("dl_gtex", "GTEx tissue enrichment", class = "btn-primary"))),
      card(card_header("Resources and citation"),
        card_body(
          p(strong("Summary statistics: "), a("figshare (MAP-D atlas)",
              href = "https://figshare.com/articles/dataset/MAP-D_protein-wide_association_summary_statistics/30007306?file=67080170",
              target = "_blank")),
          p(strong("GWAS summary statistics: "), a("figshare (BMI, HbA1c, TG/HDL)",
              href = "https://doi.org/10.6084/m9.figshare.32048550", target = "_blank")),
          p(strong("Code: "), a("github.com/stejat98/MAP-D",
              href = "https://github.com/stejat98/MAP-D", target = "_blank")),
          hr(),
          p(class = "section-note",
            "Tangirala, Isaac, Gehad, ... Tierney & Patel. A proteomic atlas links cardiometabolic ",
            "hallmarks across glycemic groups to genetic evidence and semaglutide response."),
          p(class = "section-note", "Data built on ", m$meta$built_on, " from ",
            m$meta$source_file, ".")))),
    card(card_header("Glossary"),
      card_body(tags$dl(
        tags$dt("Hallmark → protein (H-P)"),
        tags$dd("Protein difference per pooled SD of the hallmark. This is the atlas scale and ",
                "is directly comparable with trial effects."),
        tags$dt("Protein → hallmark (P-H)"),
        tags$dd("Hallmark difference per SD of protein, used in forward MR."),
        tags$dt("Opposite / same direction"),
        tags$dd("Semaglutide moves the protein against / along the atlas association with a higher hallmark."),
        tags$dt("Disattenuated correlation"),
        tags$dd("Correlation of estimates after subtracting the mean squared standard error ",
                "from each variance (Spearman's correction for attenuation)."),
        tags$dt("Colocalization"),
        tags$dd("Posterior probability that the protein and hallmark share one causal variant (PP.H4).")))))
)

# =============================================================================
# SERVER
# =============================================================================
server <- function(input, output, session) {

  updateSelectizeInput(session, "pe_gene", choices = m$search_index,
                       selected = "LEP", server = TRUE)

  # ---- Atlas ----
  at_d <- reactive(m$atlas %>% filter(Hallmark == input$at_h, Group == input$at_g))
  output$at_counts <- renderUI({
    d <- at_d()
    tagList(hr(), p(strong(sum(d$Bonferroni)), " of ", fmt_n(nrow(d)), " proteins pass Bonferroni"),
            p(class = "section-note", sum(d$Bonferroni & d$beta > 0), " higher and ",
              sum(d$Bonferroni & d$beta < 0), " lower with a higher hallmark."),
            p(class = "section-note", "Participants: ", fmt_n(max(d$n, na.rm = TRUE))))
  })
  output$at_volcano <- renderPlotly(
    plot_atlas_volcano(m$atlas, input$at_h, input$at_g, m$meta$bonf_atlas))
  output$at_table <- renderDT(dt(
    at_d() %>% filter(Bonferroni) %>% arrange(p) %>%
      transmute(Gene, beta, se, p, n) %>% round_df()))
  output$at_groupcorr <- renderPlotly(plot_group_correlation(m$profile_corr, input$at_h))
  output$at_hmcorr <- renderPlotly(plot_hallmark_correlation(m$within_corr, input$at_g))
  output$at_het <- renderDT(dt(
    m$het %>% filter(Hallmark == input$at_h) %>% arrange(Q_p) %>%
      transmute(Gene, Q, Q_p, Q_FDR, I2, pattern) %>% round_df()))

  # ---- Semaglutide ----
  st_sel <- reactive(CONTRASTS[as.integer(input$st_c), ])
  st_d <- reactive({
    s <- st_sel()
    m$step %>% filter(Hallmark == s$Hallmark, Group == s$Group, trial == s$trial,
                      estimand == input$st_est)
  })
  output$st_counts <- renderUI({
    d <- st_d() %>% filter(ukb_sig, trial_nominal)
    opp <- sum(d$direction == "opposite-direction"); same <- sum(d$direction == "same-direction")
    tagList(hr(), p(strong(nrow(d)), " proteins pass Bonferroni in UK Biobank and p < 0.05 in the trial"),
            p(span(style = "color:#0072B2;font-weight:600;", opp), " opposite direction (",
              round(100 * opp / max(nrow(d), 1)), "%)"),
            p(span(style = "color:#D55E00;font-weight:600;", same), " same direction (",
              round(100 * same / max(nrow(d), 1)), "%)"))
  })
  output$st_scatter <- renderPlotly(plot_step_scatter(st_d()))
  output$st_table <- renderDT(dt(
    st_d() %>% filter(ukb_sig, trial_nominal) %>% arrange(step_p) %>%
      transmute(Gene, ukb_beta, ukb_p, step_beta, step_p, step_fdr, direction,
                mr_beta, mr_p, mr_fdr) %>% round_df()))
  output$st_platform <- renderDT(dt(
    m$platform %>% transmute(Hallmark, Group, Trial = TRIAL_LABEL[trial], n,
                             `% same, low agreement` = pct_same_lowagree,
                             `% same, adequate agreement` = pct_same_okagree,
                             OR = OR_same_given_low, p) %>% round_df(), page = 6))

  # ---- Genetic evidence ----
  output$mr_counts <- renderUI({
    a <- m$architecture %>% filter(Hallmark == input$mr_h)
    tagList(hr(), p(strong("Bonferroni-significant")),
            p("Protein → hallmark: ", strong(a$protein_to_hallmark)),
            p("Hallmark → protein: ", strong(a$hallmark_to_protein)),
            p("Both directions: ", strong(a$both), " of ", a$tested_both, " tested in both"))
  })
  output$mr_ph_plot <- renderPlotly(plot_mr_volcano(
    m$mr_ph %>% filter(Hallmark == input$mr_h),
    sprintf("SD of %s per SD of protein", input$mr_h)))
  output$mr_hp_plot <- renderPlotly(plot_mr_volcano(
    m$mr_hp %>% filter(Hallmark == input$mr_h),
    sprintf("SD of protein per SD of %s", input$mr_h)))
  output$mr_table <- renderDT({
    h <- input$mr_h
    ph <- m$mr_ph %>% filter(Hallmark == h) %>%
      transmute(Gene, ph_beta = beta, ph_p = p, ph_FDR = FDR, ph_Bonferroni = Bonferroni)
    hp <- m$mr_hp %>% filter(Hallmark == h) %>%
      transmute(Gene, hp_beta = beta, hp_p = p, hp_FDR = FDR, hp_Bonferroni = Bonferroni)
    cl <- m$coloc %>% filter(Hallmark == h) %>% transmute(Gene, PP.H4)
    dt(full_join(ph, hp, by = "Gene") %>% left_join(cl, by = "Gene") %>%
         arrange(pmin(ph_p, hp_p, na.rm = TRUE)) %>% round_df())
  })
  output$mr_arch <- renderDT(datatable(
    m$architecture %>% transmute(Hallmark, `Protein → hallmark` = protein_to_hallmark,
                                 `Hallmark → protein` = hallmark_to_protein,
                                 `Both directions` = both, `Both, same sign` = both_same_sign,
                                 `Tested in both` = tested_both),
    rownames = FALSE, options = list(dom = "t")))
  output$mr_hba1c <- renderDT(datatable(
    m$hba1c_sets %>% transmute(Set = recode(set, GLUCOSE_PANUKB = "Glucose"),
                               Instruments = instruments, Tested = tested,
                               `FDR < 0.05` = FDR05, Bonferroni = Bonf),
    rownames = FALSE, options = list(dom = "t")))
  output$mr_coloc <- renderDT(dt(
    m$coloc %>% filter(Hallmark == input$mr_h) %>% arrange(desc(PP.H4)) %>%
      transmute(Gene, Hallmark, nsnps, PP.H3, PP.H4, top_snp_H4, Call = coloc_call) %>%
      round_df()))

  # ---- Evidence tiers ----
  tier_rows <- function(est) m$funnel %>%
    filter(mr_version == "ldclump_r2_0.001", estimand == est)
  output$tr_plot <- renderPlotly({
    s <- CONTRASTS[as.integer(input$tr_c), ]
    plot_tiers(tier_rows(input$tr_est) %>%
                 filter(Hallmark == s$Hallmark, Group == s$Group, trial == s$trial))
  })
  output$tr_table <- renderDT(dt(
    tier_rows(input$tr_est) %>%
      semi_join(CONTRASTS, by = c("Hallmark", "Group", "trial")) %>%
      transmute(Hallmark, Group, Trial = TRIAL_LABEL[trial],
                `UKB Bonferroni` = ukb_bonf, `+ trial p < 0.05` = plus_trial_nominal,
                Opposite = opposite_nominal, Same = same_nominal, `MR tested` = mr_tested,
                Exploratory = mr_nominal_concordant, Stronger = mr_fdr_concordant_trial_fdr),
    page = 10))

  # ---- Incident CAD ----
  cad_d <- reactive(m$cad %>% filter(model == input$cad_m))
  output$cad_counts <- renderUI({
    d <- cad_d()
    tagList(hr(), p(strong(sum(d$Sig, na.rm = TRUE)), " of ", fmt_n(nrow(d)),
                    " proteins at FDR < 0.05"),
            p(class = "section-note", sum(d$Sig & d$HR > 1, na.rm = TRUE), " higher risk, ",
              sum(d$Sig & d$HR < 1, na.rm = TRUE), " lower risk."),
            p(class = "section-note", fmt_n(max(d$events)), " events among ",
              fmt_n(max(d$n)), " participants."))
  })
  output$cad_volcano <- renderPlotly(plot_cad_volcano(m$cad, input$cad_m))
  output$cad_table <- renderDT(dt(
    cad_d() %>% arrange(p) %>%
      transmute(Gene, HR, HR_lo, HR_hi, p, FDR, events, n) %>% round_df()))
  output$cad_c3c4 <- renderPlotly(plot_c3_c4(m$cad_c3c4))
  output$cad_dir <- renderDT(dt(
    m$cad_direction %>% filter(model != "M_sub") %>%
      transmute(Model = model, Hallmark, Group, Trial = TRIAL_LABEL[trial],
                `n same` = n_same, `n opposite` = n_opp,
                `% CAD, same` = pct_CADsig_same, `% CAD, opposite` = pct_CADsig_opp,
                OR = fisher_OR, p = fisher_p) %>% round_df(), page = 6))

  # ---- DrugBank ----
  output$db_summary <- renderDT(datatable(
    m$drug_summary %>% filter(model %in% c("C1", "C3", "C4")) %>%
      transmute(Model = model, Proteins = proteins, Drugs = drugs, Pairs = pairs,
                `Proteins, known action` = proteins_known_action),
    rownames = FALSE, options = list(dom = "t")))
  output$db_table <- renderDT(dt(
    m$drugbank %>% filter(model == input$db_m) %>% arrange(FDR) %>%
      transmute(Gene, HR, FDR, `Lower risk needs` = needed, Drug, DrugBank,
                `Known action` = known_action, Action = action) %>% round_df()))

  # ---- Protein explorer ----
  pe <- reactive({ req(input$pe_gene); input$pe_gene })
  output$pe_name <- renderUI({
    nm <- m$names_map$Name[m$names_map$Gene == pe()]
    if (length(nm)) p(class = "section-note", nm[1])
  })
  output$pe_atlas <- renderPlotly(plot_protein_atlas(m$atlas %>% filter(Gene == pe())))
  output$pe_cad <- renderPlotly(plot_cad_models(m$cad %>% filter(Gene == pe())))
  output$pe_mr <- renderDT({
    g <- pe()
    d <- bind_rows(
      m$mr_ph %>% filter(Gene == g) %>% transmute(Direction = "Protein → hallmark",
                                                  Hallmark, beta, p, FDR, Bonferroni),
      m$mr_hp %>% filter(Gene == g) %>% transmute(Direction = "Hallmark → protein",
                                                  Hallmark, beta, p, FDR, Bonferroni)) %>%
      left_join(m$coloc %>% filter(Gene == g) %>% select(Hallmark, PP.H4), by = "Hallmark")
    datatable(round_df(d), rownames = FALSE, options = list(dom = "t", scrollX = TRUE))
  })
  output$pe_step <- renderDT({
    d <- m$step %>% filter(Gene == pe()) %>%
      semi_join(CONTRASTS, by = c("Hallmark", "Group", "trial")) %>%
      transmute(Hallmark, Group, Trial = TRIAL_LABEL[trial], Estimate = estimand,
                ukb_beta, step_beta, step_p, step_fdr, direction) %>% round_df()
    datatable(d, rownames = FALSE, options = list(dom = "t", scrollX = TRUE, pageLength = 20))
  })
  output$pe_drug <- renderDT(datatable(
    m$drugbank %>% filter(Gene == pe(), model %in% c("C1", "C3", "C4")) %>%
      transmute(Model = model, Drug, DrugBank, Action = action),
    rownames = FALSE, options = list(dom = "tp", pageLength = 8)))
  output$pe_gtex <- renderUI({
    d <- m$gtex_gene %>% filter(Gene == pe())
    if (!nrow(d)) return(p(class = "section-note", "Outside the enriched tissue gene sets."))
    p(paste(sort(unique(gsub("_", " ", d$organ))), collapse = " · "))
  })

  # ---- Downloads ----
  dl <- function(name, data) downloadHandler(
    filename = function() paste0(name, ".csv"),
    content = function(f) write.csv(data, f, row.names = FALSE))
  output$dl_atlas <- dl("mapd_atlas_pooled_sd", m$atlas)
  output$dl_step  <- dl("mapd_ukb_vs_step", m$step)
  output$dl_mr    <- dl("mapd_mr", bind_rows(
    m$mr_ph %>% mutate(direction = "protein -> hallmark"),
    m$mr_hp %>% mutate(direction = "hallmark -> protein")))
  output$dl_cad   <- dl("mapd_incident_cad", m$cad)
  output$dl_drug  <- dl("mapd_drugbank", m$drugbank)
  output$dl_gtex  <- dl("mapd_gtex", m$gtex)
}

shinyApp(ui, server)
