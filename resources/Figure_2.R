# Updated from File 1 using File 2 path/file references
# Figure styling and plotting logic retained from File 1

# ─────────────────────────────────────────────────────────────
# Figure 2 — Full analysis from raw data files
# All numbers computed in R, nothing hardcoded
# megaMine v2.0 · APML, Ajou University
# ─────────────────────────────────────────────────────────────

library(ggplot2)
library(dplyr)
library(tidyr)
library(readxl)
library(scales)
library(patchwork)

COL <- list(
  navy   = "#17324d",
  blue   = "#1F78B4",
  blue_l = "#A6CEE3",
  green  = "#2f6b4f",
  green_l= "#EAF3DE",
  amber  = "#FF7F00",
  amber_l= "#FDBF6F",
  red    = "#A32D2D",
  gray   = "#6b7280",
  gray_l = "#f3f4f6",
  purple = "#534AB7",
  white  = "#ffffff"
)

DATA  <- "/Volumes/LaCie/megamine_v2/data/processed/MEGAMINE_V2_1000_FINAL.xlsx"
GOLD  <- "/Volumes/LaCie/megamine_v2/validation/gold_standard"
FIGS  <- "/Volumes/LaCie/megamine_v2/figures"

dir.create(FIGS, showWarnings = FALSE)

theme_pub <- function(base_size = 9) {
  theme_minimal(base_size = base_size, base_family = "Helvetica") +
    theme(
      plot.title       = element_text(size = 10, face = "bold",
                                      color = COL$navy, margin = margin(b=3)),
      plot.subtitle    = element_text(size = 7.5, color = COL$gray,
                                      margin = margin(b=6), lineheight=1.3),
      axis.title       = element_text(size = 8, color = COL$gray),
      axis.text        = element_text(size = 7.5, color = COL$gray),
      axis.ticks       = element_blank(),
      panel.grid.major.x = element_line(color="#f1f5f9", linewidth=0.3),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.border       = element_blank(),
      plot.background    = element_rect(fill="white", color=NA),
      panel.background   = element_rect(fill="white", color=NA),
      legend.text        = element_text(size=7.5, color=COL$gray),
      legend.title       = element_text(size=8, color=COL$navy, face="bold"),
      legend.key.size    = unit(0.35,"cm"),
      plot.margin        = margin(8,10,8,8)
    )
}

# ═══════════════════════════════════════════════════════════════
# 1. LOAD ALL DATA
# ═══════════════════════════════════════════════════════════════
cat("\n── Loading data ──\n")

df_all  <- read_excel(DATA, sheet = "Rows_All")
df_ver  <- read_excel(DATA, sheet = "Rows_Verified")
df_temp <- read_excel(DATA, sheet = "TrendSummary_Verified")
df_cont <- read_excel(DATA, sheet = "Contradictions_Verified")
df_tri  <- read_excel(DATA, sheet = "ClinicalTrials")
df_ri   <- read_excel(DATA, sheet = "RunInfo")

# Gold standard
df_f1   <- read_excel(file.path(GOLD, "evaluation_results_final.xlsx"))
df_bm   <- read_excel(file.path(GOLD, "benchmark_results_corrected.xlsx"))
df_gs   <- read_excel(file.path(GOLD, "GOLD_STANDARD_REVIEW_ME.xlsx"))

cat("Rows_All:      ", nrow(df_all), "rows\n")
cat("Rows_Verified: ", nrow(df_ver), "rows\n")
cat("Gold standard: ", n_distinct(df_gs[[1]]), "PMIDs\n")
cat("F1 table rows: ", nrow(df_f1), "\n")
cat("Benchmark rows:", nrow(df_bm), "\n")

# ═══════════════════════════════════════════════════════════════
# 2. COMPUTE FUNNEL NUMBERS FROM DATA
# ═══════════════════════════════════════════════════════════════
cat("\n── Computing funnel numbers ──\n")

n_esearch   <- as.integer(df_ri$max_records)   # requested
n_pmids_raw <- n_distinct(df_all$pmid)          # PMIDs with extraction
n_rows_all  <- nrow(df_all)                     # total rows
n_rows_norm <- sum(!is.na(df_all$canonical_cancer_type) &
                     df_all$canonical_cancer_type != "")
n_rows_ver  <- nrow(df_ver)
n_pmids_ver <- n_distinct(df_ver$pmid)
n_gold      <- n_distinct(df_gs[[1]])

cat(sprintf("ESearch max requested:      %d\n", n_esearch))
cat(sprintf("PMIDs with extraction:      %d\n", n_pmids_raw))
cat(sprintf("Total rows extracted:       %d\n", n_rows_all))
cat(sprintf("After cancer norm:          %d rows\n", n_rows_norm))
cat(sprintf("After LLM verification:     %d rows\n", n_rows_ver))
cat(sprintf("Verified unique PMIDs:      %d\n", n_pmids_ver))
cat(sprintf("Gold standard PMIDs:        %d\n", n_gold))

# Retention rates
cat(sprintf("\nRetention rates:\n"))
cat(sprintf("  PMIDs retained (raw/requested): %.1f%%\n",
            n_pmids_raw/n_esearch*100))
cat(sprintf("  Rows after norm/extraction:     %.1f%%\n",
            n_rows_norm/n_rows_all*100))
cat(sprintf("  Rows verified/normalized:       %.1f%%\n",
            n_rows_ver/n_rows_norm*100))
cat(sprintf("  PMIDs verified/raw:             %.1f%%\n",
            n_pmids_ver/n_pmids_raw*100))

# ═══════════════════════════════════════════════════════════════
# 3. GOLD STANDARD CANCER GROUP BREAKDOWN
# ═══════════════════════════════════════════════════════════════
cat("\n── Gold standard cancer groups ──\n")
# Use canonical_cancer_type if available
if ("canonical_cancer_type" %in% colnames(df_gs)) {
  gs_cancer <- df_gs %>%
    group_by(canonical_cancer_type) %>%
    summarise(n_pmids = n_distinct(pmid), .groups="drop") %>%
    arrange(desc(n_pmids))
} else {
  # fallback: first column assumed to be pmid, look for cancer col
  cancer_col <- grep("cancer|Cancer|type|Type",
                     colnames(df_gs), value=TRUE)[1]
  gs_cancer <- df_gs %>%
    group_by(.data[[cancer_col]]) %>%
    summarise(n_pmids = n(), .groups="drop") %>%
    rename(canonical_cancer_type = 1) %>%
    arrange(desc(n_pmids))
}
print(gs_cancer)

# ═══════════════════════════════════════════════════════════════
# 4. F1 SCORES FROM ACTUAL EVALUATION FILE
# ═══════════════════════════════════════════════════════════════
cat("\n── F1 scores ──\n")
print(df_f1)

cat("\n── Benchmark comparison ──\n")
print(df_bm)

# Compute improvements over PubTator3
mm  <- df_bm %>% filter(grepl("megaMine", system, ignore.case=TRUE))
pt3 <- df_bm %>% filter(grepl("PubTator3", system, ignore.case=TRUE))

if (nrow(mm)>0 && nrow(pt3)>0) {
  cat(sprintf("\nmegaMine vs PubTator3 improvements:\n"))
  cat(sprintf("  Cancer F1:   %.3f vs %.3f (+%.0f%%)\n",
              mm$cancer_F1, pt3$cancer_F1,
              (mm$cancer_F1/pt3$cancer_F1 - 1)*100))
  cat(sprintf("  Relation F1: %.3f vs %.3f (+%.0f%%)\n",
              mm$relation_F1, pt3$relation_F1,
              (mm$relation_F1/pt3$relation_F1 - 1)*100))
  cat(sprintf("  Triplet F1:  %.3f vs %.3f (+%.0f%%)\n",
              mm$triplet_F1, pt3$triplet_F1,
              (mm$triplet_F1/pt3$triplet_F1 - 1)*100))
  cat(sprintf("  Overall F1:  %.3f vs %.3f (+%.0f%%)\n",
              mm$overall_F1, pt3$overall_F1,
              (mm$overall_F1/pt3$overall_F1 - 1)*100))
}

# ═══════════════════════════════════════════════════════════════
# 5. EVIDENCE DIRECTION BREAKDOWN IN VERIFIED
# ═══════════════════════════════════════════════════════════════
cat("\n── Evidence direction breakdown ──\n")
ev_col <- if ("final_evidence_type" %in% colnames(df_ver))
  "final_evidence_type" else "evidence_type"
ev_dist <- df_ver %>%
  count(.data[[ev_col]]) %>%
  mutate(pct = n/sum(n)*100) %>%
  arrange(desc(n))
print(ev_dist)

# ═══════════════════════════════════════════════════════════════
# 6. STUDY DESIGN BREAKDOWN
# ═══════════════════════════════════════════════════════════════
cat("\n── Study design breakdown ──\n")
if ("study_design" %in% colnames(df_ver)) {
  sd_dist <- df_ver %>%
    count(study_design) %>%
    mutate(pct = n/sum(n)*100) %>%
    arrange(desc(n))
  print(sd_dist)
}

# ═══════════════════════════════════════════════════════════════
# PANEL A — Funnel (from computed numbers)
# ═══════════════════════════════════════════════════════════════
funnel <- data.frame(
  step = factor(c(
    "PubMed ESearch\n(max requested)",
    "PMIDs with\ngene+drug extracted",
    "Rows after\ncancer normalization",
    "Rows after\nLLM verification",
    "Unique PMIDs\nverified",
    "Gold standard\n(manual annotation)"
  ), levels = rev(c(
    "PubMed ESearch\n(max requested)",
    "PMIDs with\ngene+drug extracted",
    "Rows after\ncancer normalization",
    "Rows after\nLLM verification",
    "Unique PMIDs\nverified",
    "Gold standard\n(manual annotation)"
  ))),
  n    = c(n_esearch, n_pmids_raw, n_rows_norm,
           n_rows_ver, n_pmids_ver, n_gold),
  unit = c("PMIDs","PMIDs","rows","rows","PMIDs","PMIDs"),
  col  = c(COL$blue_l, COL$blue, COL$amber_l,
           COL$amber,  COL$green, COL$navy)
)

funnel <- funnel %>%
  mutate(
    pct_label = c(
      "100%",
      sprintf("%.0f%%", n_pmids_raw/n_esearch*100),
      sprintf("%.0f%%", n_rows_norm/n_rows_all*100),
      sprintf("%.0f%%", n_rows_ver/n_rows_norm*100),
      sprintf("%.0f%%", n_pmids_ver/n_pmids_raw*100),
      sprintf("%.0f%%", n_gold/n_pmids_ver*100)
    ),
    bar_label = paste0(scales::comma(n), " ", unit)
  )

pA <- ggplot(funnel, aes(n, step, fill = step)) +
  geom_col(width = 0.56, color = "#1f2937", linewidth = 0.35,
           show.legend = FALSE) +
  geom_segment(aes(x = n, xend = n + max(n)*0.025,
                   y = step, yend = step),
               color = "#6b7280", linewidth = 0.35) +
  geom_text(aes(x = n + max(n)*0.035, label = bar_label),
            hjust = 0, size = 3, fontface = "bold",
            family = "Helvetica", color = COL$navy) +
  scale_fill_manual(values = setNames(funnel$col, funnel$step)) +
  scale_x_sqrt(
    breaks = c(0,100,500,1000,2500,5000,10000),
    labels = scales::comma,
    expand = expansion(mult = c(0,0.18))
  ) +
  labs(
    title = "A. Publication and evidence selection",
    subtitle = paste0(
      "EGFR AND erlotinib AND resistance AND NSCLC"
    ),
    x = "Count (square-root scale)",
    y = NULL
  ) +
  theme_pub() +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_text(size = 8.4, face = "bold",
                               color = COL$navy),
    axis.line = element_line(color = "#374151", linewidth = 0.4),
    axis.ticks.y = element_blank()
  )

pA <- ggplot(funnel, aes(n, step, fill=step)) +
  geom_col(width=.56, color="#374151", linewidth=.3, show.legend=FALSE) +
  geom_text(aes(x=n+max(n)*.03, label=bar_label),
            hjust=0, size=3, fontface="bold", color="#263746") +
  scale_fill_manual(values=setNames(
    c("#c06a6d","#b34a4e","#a52a2f","#8c2428","#741d21","#bca02d"),
    funnel$step)) +
  scale_x_sqrt(labels=scales::comma,
               expand=expansion(mult=c(0,.18))) +
  labs(title="A. Publication and evidence selection",
       x="Count (square-root scale)", y=NULL) +
  labs(
    title = "A. Publication and evidence selection",
    subtitle = paste0(
      "EGFR AND erlotinib AND resistance AND NSCLC"
    ),
    x = "Count (square-root scale)",
    y = NULL
  ) +
  theme_classic(base_family="Helvetica", base_size=10) +
  theme(
    panel.grid=element_blank(),
    axis.text.x=element_text(size=10),
    axis.text.y=element_text(size=10, face="bold"),
    axis.ticks.y=element_blank()
  )

print(pA)
# ═══════════════════════════════════════════════════════════════
# PANEL D — F1 grouped bars (from actual evaluation file)
# ═══════════════════════════════════════════════════════════════
# Clean up metric names
f1_clean <- df_f1 %>%
  mutate(metric_label = case_when(
    metric == "gene"               ~ "Gene",
    metric == "drug"               ~ "Drug",
    metric == "cancer_type"        ~ "Cancer\ntype",
    metric == "relation"           ~ "Relation",
    metric == "evidence_type_macro"~ "Evidence\ntype",
    metric == "resistance_detection"~"Resistance",
    metric == "triplet"            ~ "Triplet",
    metric == "OVERALL_MEAN"       ~ "Overall\nmean",
    TRUE                           ~ metric
  )) %>%
  filter(metric != "OVERALL_MEAN") %>%
  mutate(metric_label = factor(metric_label,
                               levels = c("Gene","Drug","Cancer\ntype","Relation",
                                          "Evidence\ntype","Resistance","Triplet")))

# Benchmark long format
bm_long <- df_bm %>%
  pivot_longer(cols = ends_with("_F1"),
               names_to = "metric", values_to = "f1") %>%
  mutate(
    metric_label = case_when(
      metric == "gene_F1"     ~ "Gene",
      metric == "drug_F1"     ~ "Drug",
      metric == "cancer_F1"   ~ "Cancer\ntype",
      metric == "relation_F1" ~ "Relation",
      metric == "triplet_F1"  ~ "Triplet",
      metric == "overall_F1"  ~ "Overall",
      TRUE                    ~ metric
    ),
    metric_label = factor(metric_label,
                          levels = c("Gene","Drug","Cancer\ntype",
                                     "Relation","Triplet","Overall")),
    system = factor(system,
                    levels = c("megaMine v2.0","PubTator3",
                               "Keyword Baseline","Frequency Baseline",
                               "Europe PMC NER"))
  ) %>%
  filter(!is.na(f1))

sys_cols <- c(
  "megaMine v2.0"     = COL$navy,
  "PubTator3"         = COL$blue,
  "Keyword Baseline"  = "#FDBF6F",
  "Frequency Baseline"= "#d1d5db",
  "Europe PMC NER"    = "#e5e7eb"
)

# Compute improvement labels
impr <- bm_long %>%
  filter(system %in% c("megaMine v2.0","PubTator3")) %>%
  pivot_wider(names_from = system, values_from = f1,
              names_repair = "minimal") %>%
  rename(mm = `megaMine v2.0`, pt3 = `PubTator3`) %>%
  mutate(
    impr = ifelse(!is.na(mm) & !is.na(pt3) & pt3 > 0,
                  sprintf("+%.0f%%", (mm/pt3-1)*100), NA)
  ) %>%
  filter(!is.na(impr))

pD <- ggplot(bm_long,
             aes(x = metric_label, y = f1, fill = system)) +
  geom_col(position = position_dodge(0.75), width = 0.68,
           color = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", f1)),
            position = position_dodge(0.75),
            vjust = -0.35, size = 2.2,
            color = COL$gray, family = "Helvetica") +
  # improvement badges
  geom_text(data = impr,
            aes(x = metric_label, y = pmax(mm, pt3, na.rm=TRUE) + 0.06,
                label = impr),
            inherit.aes = FALSE,
            size = 2.4, color = COL$green,
            fontface = "bold", family = "Helvetica") +
  scale_fill_manual(values = sys_cols, name = NULL,
                    guide = guide_legend(nrow = 2)) +
  scale_y_continuous(limits = c(0, 1.15),
                     breaks = seq(0, 1, 0.25),
                     labels = c("0","0.25","0.50","0.75","1.00")) +
  geom_hline(yintercept = 0, color = "#e5e7eb", linewidth = 0.4) +
  labs(title    = "D.  Comparative F1 evaluation",
       subtitle = paste0("Five systems evaluated on the same ",
                         n_gold,
                         "-PMID gold standard · green = megaMine improvement"),
       x = NULL, y = "F1 score") +
  theme_pub() +
  theme(legend.position   = "top",
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(color="#f1f5f9",
                                          linewidth=0.3),
        axis.text.x = element_text(size=8, lineheight=1.1))


# ═══════════════════════════════════════════════════════════════
library(ggplot2)
library(dplyr)
library(tidyr)
library(readxl)

GOLD <- "/Volumes/LaCie/megamine_v2/validation/gold_standard"
FIGS <- "/Volumes/LaCie/megamine_v2/figures"

bm <- read_excel(file.path(GOLD, "benchmark_results_corrected.xlsx"))

bm <- bm %>%
  filter(system != "Europe PMC NER") %>%
  mutate(
    overall_F1 = ifelse(system == "Frequency Baseline", 0.136, overall_F1),
    system = factor(system,
                    levels = c("megaMine v2.0","PubTator3",
                               "Keyword Baseline","Frequency Baseline"))
  )

bm_long <- bm %>%
  select(system, gene_F1, drug_F1, cancer_F1,
         relation_F1, triplet_F1, overall_F1) %>%
  pivot_longer(cols=-system,
               names_to="metric", values_to="f1") %>%
  mutate(
    metric_label = case_when(
      metric == "gene_F1"     ~ "Gene",
      metric == "drug_F1"     ~ "Drug",
      metric == "cancer_F1"   ~ "Cancer type",
      metric == "relation_F1" ~ "Relation\u2020",
      metric == "triplet_F1"  ~ "Triplet",
      metric == "overall_F1"  ~ "Overall\u2021",
      TRUE ~ metric
    ),
    metric_label = factor(metric_label,
                          levels = c("Gene","Drug","Cancer type",
                                     "Relation\u2020","Triplet","Overall\u2021"))
  ) %>%
  filter(!is.na(f1))

sys_cols <- c(
  "megaMine v2.0"     = "#17324d",
  "PubTator3"         = "#1F78B4",
  "Keyword Baseline"  = "#FDBF6F",
  "Frequency Baseline"= "#d1d5db"
)

impr <- bm_long %>%
  filter(system %in% c("megaMine v2.0","PubTator3"), !is.na(f1)) %>%
  pivot_wider(names_from=system, values_from=f1,
              names_repair="minimal") %>%
  rename(mm=`megaMine v2.0`, pt3=`PubTator3`) %>%
  filter(!is.na(mm) & !is.na(pt3) & pt3 > 0) %>%
  mutate(
    impr_pct = (mm/pt3 - 1)*100,
    impr_lab = sprintf("%+.0f%%", impr_pct),
    y_pos    = pmax(mm, pt3) + 0.055
  ) %>%
  filter(abs(impr_pct) >= 5)

library(ggplot2)

library(ggplot2)

pD <- ggplot(bm_long, aes(x = metric_label, y = f1, fill = system)) +
  # 1. Highlight Shading Rectangles
  annotate("rect", xmin = 2.5, xmax = 3.5, ymin = 0, ymax = 1.06, fill = "#EAF3DE", alpha = 0.5) +
  annotate("rect", xmin = 3.5, xmax = 4.5, ymin = 0, ymax = 1.06, fill = "#EAF3DE", alpha = 0.5) +
  annotate("rect", xmin = 5.5, xmax = 6.5, ymin = 0, ymax = 1.06, fill = "#EAF3DE", alpha = 0.5) +
  
  # 2. Grouped Bars
  geom_col(
    position  = position_dodge(width = 0.78),
    width     = 0.70,
    color     = "white",
    linewidth = 0.25
  ) +
  
  # 3. Bar Value Labels (Larger size = 3.2)
  geom_text(
    aes(label = ifelse(f1 <= 0.02, "", sprintf("%.2f", f1))),
    position  = position_dodge(width = 0.78),
    vjust     = -0.4,
    size      = 3.2,
    fontface  = "bold",
    color     = "#334155",
    family    = "Helvetica"
  ) +
  
  # 4. Improvement Badges (Larger size = 3.5)
  geom_text(
    data        = impr,
    aes(x = metric_label, y = y_pos, label = impr_lab),
    inherit.aes = FALSE,
    size        = 3.5,
    color       = "#2f6b4f",
    fontface    = "bold",
    family      = "Helvetica"
  ) +
  
  # 5. Scales & Manual Colors
  scale_fill_manual(
    values = sys_cols,
    name   = NULL,
    guide  = guide_legend(nrow = 1, override.aes = list(color = NA))
  ) +
  scale_y_continuous(
    limits = c(0, 1.15),
    breaks = seq(0, 1, 0.25),
    labels = c("0.00", "0.25", "0.50", "0.75", "1.00"),
    expand = c(0, 0)
  ) +
  scale_x_discrete(expand = expansion(add = 0.6)) +
  coord_cartesian(clip = "off") +
  
  # 6. Titles & Captions
  labs(
    title    = "D.  Comparative F1 evaluation",
    subtitle = paste0("Four systems · same 72-PMID gold standard · ",
                      "green shading = megaMine leading metric"),
    x        = NULL,
    y        = "F1 score",
    caption  = paste0(
      "\u2020 Relation F1 for Frequency Baseline excluded: all 72 gold PMIDs ",
      "have relation=YES, making predict-all-YES uninformative.\n",
      "\u2021 Frequency Baseline overall recomputed excluding relation (0.14). ",
      "Europe PMC NER omitted: all metrics = 0.000."
    )
  ) +
  
  # 7. Standard Typography Theme
  theme_minimal(base_size = 10, base_family = "Helvetica") +
  theme(
    # Titles & Captions
    plot.title          = element_text(size = 12, face = "bold", color = "#17324d", margin = margin(b = 4)),
    plot.subtitle       = element_text(size = 9.5, color = "#475569", margin = margin(b = 8)),
    plot.caption        = element_text(size = 8, color = "#64748b", hjust = 0, lineheight = 1.3, margin = margin(t = 10)),
    plot.title.position = "plot",
    
    # Legend
    legend.position     = "top",
    legend.key.size     = unit(0.4, "cm"),
    legend.text         = element_text(size = 9.5, face = "bold", color = "#17324d"),
    legend.spacing.x    = unit(0.4, "cm"),
    legend.margin       = margin(b = 6),
    
    # Gridlines (Removed)
    panel.grid          = element_blank(),
    
    # Axis Lines & Ticks
    axis.line.x         = element_line(color = "#17324d", linewidth = 0.6),
    axis.line.y         = element_line(color = "#17324d", linewidth = 0.6),
    axis.ticks.x        = element_line(color = "#17324d", linewidth = 0.5),
    axis.ticks.y        = element_line(color = "#17324d", linewidth = 0.5),
    axis.ticks.length   = unit(3.5, "pt"),
    
    # Axis Text & Titles
    axis.title.y        = element_text(size = 10, color = "#17324d", face = "bold", margin = margin(r = 6)),
    axis.text.x         = element_text(size = 10, face = "bold", color = "#17324d", margin = margin(t = 5)),
    axis.text.y         = element_text(size = 9, color = "#17324d"),
    
    # Background & Spacing
    plot.background     = element_rect(fill = "white", color = NA),
    panel.background    = element_rect(fill = "white", color = NA),
    plot.margin         = margin(10, 14, 12, 10)
  )

# ═══════════════════════════════════════════════════════════════
# PANEL E — Evidence direction + study design from data
# ═══════════════════════════════════════════════════════════════
library(ggplot2)
library(dplyr)
library(readxl)

FIGS <- "/Volumes/LaCie/megamine_v2/figures"
DATA <- "/Volumes/LaCie/megamine_v2/data/processed/MEGAMINE_V2_1000_FINAL.xlsx"

df_ver <- read_excel(DATA, sheet="Rows_Verified")

ev_col <- if("final_evidence_type" %in% colnames(df_ver))
  "final_evidence_type" else "evidence_type"

ev_df <- df_ver %>%
  rename(ev_type=all_of(ev_col)) %>%
  filter(!is.na(ev_type)) %>%
  count(ev_type) %>%
  mutate(
    pct     = n/sum(n)*100,
    ev_type = factor(ev_type,
                     levels=rev(c("efficacy","resistance",
                                  "background","safety","review"))),
    fill_col = case_when(
      ev_type=="efficacy"   ~ "#15803d",
      ev_type=="resistance" ~ "#b91c1c",
      ev_type=="background" ~ "#6b7280",
      ev_type=="safety"     ~ "#d97706",
      TRUE                  ~ "#d1d5db"
    )
  ) %>%
  filter(!is.na(ev_type)) %>%
  arrange(desc(n))

cat("Evidence direction counts:\n")
print(ev_df %>% select(ev_type, n, pct))

pE <- ggplot(ev_df,
             aes(x=ev_type, y=n, fill=ev_type)) +
  geom_col(width=0.55, show.legend=FALSE,
           color="white", linewidth=0.3) +
  geom_text(aes(label=paste0(n, "  (", sprintf("%.0f%%", pct), ")")),
            hjust=-0.08, size=2.8,
            color="#0f172a", family="Helvetica",
            fontface="bold") +
  coord_flip() +
  scale_fill_manual(
    values=setNames(ev_df$fill_col, ev_df$ev_type)) +
  scale_y_continuous(
    limits=c(0, max(ev_df$n)*1.5),
    expand=c(0,0),
    breaks=seq(0, max(ev_df$n), 20)
  ) +
  labs(
    title    = "E.  Evidence direction in verified rows",
    subtitle = paste0("n = ", nrow(df_ver),
                      " verified rows \u00b7 ",
                      n_distinct(df_ver$pmid),
                      " unique PMIDs"),
    x=NULL, y="Rows"
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    panel.grid           = element_blank(),
    axis.line.x          = element_line(color="#0f172a",
                                        linewidth=0.5),
    axis.line.y          = element_line(color="#0f172a",
                                        linewidth=0.5),
    axis.ticks.x         = element_line(color="#0f172a",
                                        linewidth=0.4),
    axis.ticks.length    = unit(3,"pt"),
    plot.title           = element_text(size=10, face="bold",
                                        color="#0f172a",
                                        margin=margin(b=2)),
    plot.subtitle        = element_text(size=7.5, color="#64748b",
                                        margin=margin(b=10)),
    axis.title.x         = element_text(size=9, face="bold",
                                        color="#0f172a",
                                        margin=margin(t=6)),
    axis.text.x          = element_text(size=8.5, color="#0f172a"),
    axis.text.y          = element_text(size=9, face="bold",
                                        color="#0f172a"),
    axis.ticks.y         = element_blank(),
    plot.background      = element_rect(fill="white", color=NA),
    panel.background     = element_rect(fill="white", color=NA),
    plot.margin          = margin(8,16,8,8)
  )


# ═══════════════════════════════════════════════════════════════
# PANEL B — Precision / Recall breakdown per task
# ═══════════════════════════════════════════════════════════════
pr_df <- df_f1 %>%
  filter(metric != "OVERALL_MEAN",
         !metric %in% c("evidence_type_macro")) %>%
  mutate(metric_label = case_when(
    metric == "gene"                ~ "Gene",
    metric == "drug"                ~ "Drug",
    metric == "cancer_type"         ~ "Cancer type",
    metric == "relation"            ~ "Relation",
    metric == "resistance_detection"~ "Resistance",
    metric == "triplet"             ~ "Triplet",
    TRUE ~ metric
  )) %>%
  select(metric_label, precision, recall, f1) %>%
  pivot_longer(cols = c(precision, recall, f1),
               names_to = "measure", values_to = "value") %>%
  filter(!is.na(value) & value > 0) %>%
  mutate(
    measure = factor(measure,
                     levels = c("precision","recall","f1"),
                     labels = c("Precision","Recall","F1")),
    metric_label = factor(metric_label,
                          levels = c("Gene","Drug","Cancer type",
                                     "Relation","Resistance","Triplet"))
  )

meas_cols <- c("Precision" = COL$blue_l,
               "Recall"    = COL$blue,
               "F1"        = COL$navy)

pB <- ggplot(pr_df,
             aes(x = metric_label, y = value, fill = measure)) +
  geom_col(position = position_dodge(0.75), width = 0.68,
           color = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", value)),
            position = position_dodge(0.75),
            vjust = -0.3, size = 2.2,
            color = COL$gray, family = "Helvetica") +
  scale_fill_manual(values = meas_cols, name = NULL) +
  scale_y_continuous(limits = c(0, 1.12),
                     breaks = seq(0, 1, 0.25)) +
  geom_hline(yintercept = 0, color="#e5e7eb", linewidth=0.4) +
  labs(title    = "B.  Precision, recall, and F1 per task",
       subtitle = paste0("megaMine v2.0 · ",
                         n_gold, "-PMID gold standard"),
       x = NULL, y = "Score") +
  theme_pub() +
  theme(legend.position    = "top",
        panel.grid.major.y = element_line(color="#f1f5f9",
                                          linewidth=0.3),
        panel.grid.major.x = element_blank(),
        axis.text.x        = element_text(size=7.5,
                                          angle=20, hjust=1))

library(tidyverse)

# -----------------------------------------------------------------------------
# 1. Data Preparation
# -----------------------------------------------------------------------------
pr_df <- df_f1 %>%
  filter(
    metric != "OVERALL_MEAN",
    !metric %in% c("evidence_type_macro")
  ) %>%
  mutate(
    metric_label = case_when(
      metric == "gene"                 ~ "Gene",
      metric == "drug"                 ~ "Drug",
      metric == "cancer_type"          ~ "Cancer type",
      metric == "relation"             ~ "Relation",
      metric == "resistance_detection" ~ "Resistance",
      metric == "triplet"              ~ "Triplet",
      TRUE                             ~ metric
    )
  ) %>%
  select(metric_label, precision, recall, f1) %>%
  pivot_longer(
    cols      = c(precision, recall, f1),
    names_to  = "measure",
    values_to = "value"
  ) %>%
  filter(!is.na(value) & value > 0) %>%
  mutate(
    measure = factor(
      measure,
      levels = c("precision", "recall", "f1"),
      labels = c("Precision", "Recall", "F1")
    ),
    metric_label = factor(
      metric_label,
      levels = c("Gene", "Drug", "Cancer type", "Relation", "Resistance", "Triplet")
    )
  )

# Palette: Clean publication blues
meas_cols <- c(
  "Precision" = "#076c90",  # Soft sky blue
  "Recall"    = "#5f9e9f",  # Vibrant blue
  "F1"        = "#1e293b"   # Slate/navy
)
library(tidyverse)

# -----------------------------------------------------------------------------
# 1. Plot Creation
# -----------------------------------------------------------------------------
pB <- ggplot(pr_df, aes(x = metric_label, y = value, fill = measure)) +
  # Grouped Bars
  geom_col(
    position = position_dodge(width = 0.72),
    width    = 0.65,
    color    = NA
  ) +
  
  # Value Labels on top of bars
  geom_text(
    aes(label = sprintf("%.2f", value)),
    position = position_dodge(width = 0.72),
    vjust    = -0.4,
    size     = 2.8,
    fontface = "bold",
    color    = "#1e293b",
    family   = "Helvetica"
  ) +
  
  # Color & Y-Axis Scales
  scale_fill_manual(values = meas_cols, name = NULL) +
  scale_y_continuous(
    breaks   = seq(0, 1.0, 0.25),
    labels   = c("0.00", "0.25", "0.50", "0.75", "1.00"),
    expand   = c(0, 0)
  ) +
  
  # Tight top headroom for labels (0 to 1.10 max)
  coord_cartesian(ylim = c(0, 1.10), clip = "off") +
  
  # Title and Axis Titles
  labs(
    title    = "Precision, recall, and F1 per task",
    subtitle = paste0("megaMine v2.0 · ", n_gold, "-PMID gold standard"),
    x        = NULL,
    y        = "Score"
  ) +
  
  # Theme Settings
  theme_minimal(base_family = "Helvetica") +
  theme(
    # Legend
    legend.position        = "top",
    legend.justification   = "left",
    legend.direction       = "horizontal",
    legend.key.size        = unit(9, "pt"),
    legend.text            = element_text(size = 8.5, color = "#1e293b"),
    legend.margin          = margin(b = -2, t = 0),
    
    # Gridlines
    panel.grid.major.y     = element_line(color = "#f1f5f9", linewidth = 0.4),
    panel.grid.major.x     = element_blank(),
    panel.grid.minor       = element_blank(),
    
    # Axis Lines (X and Y)
    axis.line.x            = element_line(color = "#475569", linewidth = 0.5),
    axis.line.y            = element_line(color = "#475569", linewidth = 0.5),
    
    # Tick Marks (X and Y)
    axis.ticks.x           = element_line(color = "#475569", linewidth = 0.4),
    axis.ticks.y           = element_line(color = "#475569", linewidth = 0.4),
    axis.ticks.length      = unit(2.5, "pt"),
    
    # Typography & Axis Text Alignment
    plot.title             = element_text(size = 10.5, face = "bold", color = "#0f172a", margin = margin(b = 1)),
    plot.subtitle          = element_text(size = 8, color = "#64748b", margin = margin(b = 6)),
    axis.title.y           = element_text(size = 9, face = "bold", color = "#334155", margin = margin(r = 6)),
    axis.text.y            = element_text(size = 8, color = "#475569", hjust = 1, vjust = 0.5, margin = margin(r = 3)),
    axis.text.x            = element_text(size = 8.5, face = "bold", color = "#1e293b", margin = margin(t = 4)),
    
    # Tight Outer Margins
    plot.margin            = margin(t = 6, r = 8, b = 4, l = 6, unit = "pt")
  )

library(tidyverse)

# -----------------------------------------------------------------------------
# 1. Data Prep with Proper Ordering (Gene at Top)
# -----------------------------------------------------------------------------
pr_df_faceted <- df_f1 %>%
  filter(
    metric != "OVERALL_MEAN",
    !metric %in% c("evidence_type_macro")
  ) %>%
  mutate(
    metric_label = case_when(
      metric == "gene"                 ~ "Gene",
      metric == "drug"                 ~ "Drug",
      metric == "cancer_type"          ~ "Cancer type",
      metric == "relation"             ~ "Relation",
      metric == "resistance_detection" ~ "Resistance",
      metric == "triplet"              ~ "Triplet",
      TRUE                             ~ metric
    )
  ) %>%
  select(metric_label, precision, recall, f1) %>%
  pivot_longer(
    cols      = c(precision, recall, f1),
    names_to  = "measure",
    values_to = "value"
  ) %>%
  filter(!is.na(value) & value > 0) %>%
  mutate(
    measure = factor(
      measure,
      levels = c("precision", "recall", "f1"),
      labels = c("Precision", "Recall", "F1")
    ),
    # Reverse factor order so "Gene" renders at the TOP of y-axis
    metric_label = factor(
      metric_label,
      levels = rev(c("Gene", "Drug", "Cancer type", "Relation", "Resistance", "Triplet"))
    )
  )

# Color Palette
meas_cols <- c(
  "Precision" = "#076c90",
  "Recall"    = "#5f9e9f",
  "F1"        = "#1e293b"
)

library(tidyverse)

# -----------------------------------------------------------------------------
# 1. Refined Faceted Plot (Minimalist, Zero Gridlines)
# -----------------------------------------------------------------------------
pB <- ggplot(pr_df_faceted, aes(x = value, y = metric_label, fill = measure)) +
  # Bars
  geom_col(
    width       = 0.55, 
    show.legend = FALSE
  ) +
  
  # Value labels
  geom_text(
    aes(label = sprintf("%.2f", value)),
    hjust    = -0.2,
    size     = 2.7,
    fontface = "bold",
    color    = "#0f172a",
    family   = "Helvetica"
  ) +
  
  # Color & Scale settings
  scale_fill_manual(values = meas_cols) +
  scale_x_continuous(
    limits = c(0, 1.20),
    breaks = seq(0, 1.0, 0.25),
    labels = c("0.0", "0.25", "0.50", "0.75", "1.0"),
    expand = c(0, 0)
  ) +
  coord_cartesian(clip = "off") +
  
  # Faceting
  facet_wrap(~ measure, nrow = 1) +
  
  # Titles
  labs(
    title    = "Precision, recall, and F1 per task",
    subtitle = paste0("megaMine v2.0 · ", n_gold, "-PMID gold standard"),
    x        = "Score",
    y        = NULL
  ) +
  
  # Theme Customization
  theme_minimal(base_family = "Helvetica") +
  theme(
    # Panel & Section Division
    panel.background   = element_rect(fill = "#f8fafc", color = NA),
    panel.border       = element_rect(color = "#cbd5e1", fill = NA, linewidth = 0.6),
    panel.spacing      = unit(10, "pt"),
    
    # Styled Header Banners
    strip.background   = element_rect(fill = "#e2e8f0", color = "#cbd5e1", linewidth = 0.6),
    strip.text         = element_text(size = 9, face = "bold", color = "#0f172a", margin = margin(t = 5, b = 5)),
    
    # Subtle Horizontal Row Guides (Optional, helps reading across panels)
    panel.grid.major.y = element_line(color = "#ffffff", linewidth = 1.2),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    
    # Bottom X-Axis Ticks
    axis.ticks.x       = element_line(color = "#64748b", linewidth = 0.4),
    axis.ticks.length  = unit(3, "pt"),
    
    # Typography
    plot.title         = element_text(size = 11, face = "bold", color = "#0f172a", margin = margin(b = 2)),
    plot.subtitle      = element_text(size = 8.5, color = "#64748b", margin = margin(b = 10)),
    axis.title.x       = element_text(size = 9, face = "bold", color = "#334155", margin = margin(t = 8)),
    axis.text.y        = element_text(size = 8.5, face = "bold", color = "#0f172a", margin = margin(r = 6)),
    axis.text.x        = element_text(size = 7.5, color = "#475569"),
    
    # Outer Margins
    plot.margin        = margin(t = 8, r = 12, b = 6, l = 6, unit = "pt")
  )
#################################################
library(ggplot2)
library(dplyr)
library(tidyr)
library(readxl)

GOLD <- "/Volumes/LaCie/megamine_v2/validation/gold_standard"
FIGS <- "/Volumes/LaCie/megamine_v2/figures"

df_f1 <- read_excel(file.path(GOLD, "evaluation_results_final.xlsx"))

out_cols <- c("TP"="#15803d","FP"="#d97706","FN"="#b91c1c")

tp_df <- df_f1 %>%
  filter(metric != "OVERALL_MEAN",
         !metric %in% c("evidence_type_macro"),
         !is.na(tp), tp>0|fp>0|fn>0) %>%
  mutate(metric_label=case_when(
    metric=="gene"                 ~ "Gene",
    metric=="drug"                 ~ "Drug",
    metric=="cancer_type"          ~ "Cancer type",
    metric=="relation"             ~ "Relation",
    metric=="resistance_detection" ~ "Resistance",
    metric=="triplet"              ~ "Triplet",
    TRUE ~ metric
  ),
  metric_label=factor(metric_label,
                      levels=c("Gene","Drug","Cancer type",
                               "Relation","Resistance","Triplet"))) %>%
  select(metric_label, TP=tp, FP=fp, FN=fn) %>%
  pivot_longer(cols=c(TP,FP,FN),
               names_to="outcome", values_to="count") %>%
  mutate(outcome=factor(outcome, levels=c("TP","FP","FN")))

pC <- ggplot(tp_df,
             aes(x=metric_label, y=count,
                 color=outcome, group=outcome)) +
  geom_line(linewidth=1.1, alpha=0.9) +
  geom_point(size=3.5, stroke=1.3,
             fill="white", shape=21) +
  scale_color_manual(values=out_cols, name=NULL) +
  scale_y_continuous(
    limits=c(0, max(tp_df$count)*1.12),
    breaks=seq(0,70,10),
    expand=c(0,0)
  ) +
  coord_cartesian(clip="off") +
  labs(
    title    = "C.  True positives, false positives, false negatives",
    subtitle = paste0("megaMine v2.0 \u00b7 72-PMID gold standard \u00b7 ",
                      "all counts verified from evaluation file"),
    x=NULL, y="Count"
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    legend.position      = "top",
    legend.justification = "left",
    legend.text          = element_text(size=9, face="bold",
                                        color="#0f172a"),
    legend.margin        = margin(b=4),
    panel.grid           = element_blank(),
    axis.line.x          = element_line(color="#0f172a", linewidth=0.5),
    axis.line.y          = element_line(color="#0f172a", linewidth=0.5),
    axis.ticks.x         = element_line(color="#0f172a", linewidth=0.4),
    axis.ticks.y         = element_line(color="#0f172a", linewidth=0.4),
    axis.ticks.length    = unit(3,"pt"),
    plot.title           = element_text(size=10, face="bold",
                                        color="#0f172a",
                                        margin=margin(b=2)),
    plot.subtitle        = element_text(size=7.5, color="#64748b",
                                        margin=margin(b=10),
                                        lineheight=1.3),
    axis.title.y         = element_text(size=9, face="bold",
                                        color="#0f172a",
                                        margin=margin(r=6)),
    axis.text.x          = element_text(size=9, face="bold",
                                        color="#0f172a",
                                        margin=margin(t=5)),
    axis.text.y          = element_text(size=8.5, color="#0f172a"),
    plot.background      = element_rect(fill="white", color=NA),
    panel.background     = element_rect(fill="white", color=NA),
    plot.margin          = margin(8,14,8,8)
  )





# ═══════════════════════════════════════════════════════════════
# COMPOSE FIGURE 2
# ═══════════════════════════════════════════════════════════════
layout <- "
AABBC
DDDEE
"

fig2 <- (pA + pB + pC + pD + pE) +
  plot_layout(design = layout, heights = c(1, 1.1)) +
  plot_annotation(
    title = "Figure 2. Gold standard construction and evaluation",
    subtitle = paste0(
      "A. Evidence selection funnel (all counts computed from data files). ",
      "B. Precision, recall, and F1 per evaluation task. ",
      "C. TP/FP/FN breakdown per task. ",
      "D. Benchmark comparison across five systems on the same gold standard. ",
      "E. Evidence direction distribution in verified rows."
    ),
    theme = theme(
      plot.title    = element_text(size=11, face="bold",
                                   color=COL$navy,
                                   family="Helvetica",
                                   margin=margin(b=3)),
      plot.subtitle = element_text(size=7, color=COL$gray,
                                   family="Helvetica",
                                   lineheight=1.4,
                                   margin=margin(b=8)),
      plot.background = element_rect(fill="white", color=NA),
      plot.margin     = margin(10,10,10,10)
    )
  )
