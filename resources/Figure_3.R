cat > /Volumes/LaCie/megamine_v2/figures/figure3_corpus.R << 'REOF'
library(ggplot2)
library(dplyr)
library(tidyr)
library(readxl)
library(scales)
library(patchwork)

DATA <- "/Volumes/LaCie/megamine_v2/data/processed/MEGAMINE_V2_1000_FINAL.xlsx"
FIGS <- "/Volumes/LaCie/megamine_v2/figures"

COL <- list(
  navy="#17324d", blue="#1F78B4", blue_l="#A6CEE3",
  green="#2f6b4f", green_l="#EAF3DE",
  amber="#FF7F00", amber_l="#FDBF6F",
  red="#b91c1c", gray="#6b7280"
)

cat("Loading data...\n")
df_all <- read_excel(DATA, sheet="Rows_All")
df_ver <- read_excel(DATA, sheet="Rows_Verified")

n_pmids_raw <- n_distinct(df_all$pmid)
n_rows_all  <- nrow(df_all)
n_llm_eval  <- sum(df_all$llm_verified %in% c("yes","no"))
n_rows_ver  <- nrow(df_ver)
n_pmids_ver <- n_distinct(df_ver$pmid)
n_triplets  <- 36
n_nodes     <- 417
n_edges     <- 1562

# Verify pipeline behavior for non-therapeutic rows
cat("LLM status for non-therapeutic rows:\n")
df_all %>%
  filter(evidence_type %in% c("safety","toxicity","background")) %>%
  group_by(evidence_type, llm_verified) %>%
  summarise(n=n(), .groups="drop") %>% print()

# Compute efficacy heatmap coverage
hm_eff_check <- df_ver %>%
  filter(!is.na(biomarker) & !is.na(drug_primary)) %>%
  filter(final_evidence_type %in%
           c("efficacy","post_resistance_efficacy"))

top_genes <- df_ver %>%
  filter(!is.na(biomarker)) %>%
  count(biomarker,sort=TRUE) %>% head(8) %>% pull(biomarker)

top_drugs <- df_ver %>%
  filter(!is.na(drug_primary)) %>%
  count(drug_primary,sort=TRUE) %>% head(8) %>% pull(drug_primary)

eff_covered <- hm_eff_check %>%
  filter(biomarker %in% top_genes,
         drug_primary %in% top_drugs) %>% nrow()
eff_total   <- nrow(hm_eff_check)

res_check <- df_ver %>%
  filter(!is.na(biomarker) & !is.na(drug_primary)) %>%
  filter(final_evidence_type=="resistance" |
           resistance_evidence=="yes")
res_covered <- res_check %>%
  filter(biomarker %in% top_genes,
         drug_primary %in% top_drugs) %>% nrow()
res_total <- nrow(res_check)

cat(sprintf("Efficacy heatmap: %d of %d rows covered\n",
            eff_covered, eff_total))
cat(sprintf("Resistance heatmap: %d of %d rows covered\n",
            res_covered, res_total))

# ── PANEL A — Evidence-processing summary ─────────────────────
# Fix Panel A — run in R

steps <- data.frame(
  step=factor(c(
    "Retrieved PMIDs",
    "Rule-derived\ncandidate rows",
    "LLM-evaluated\nrows",
    "Rows passing\nLLM verification",
    "Unique verified\nPMIDs",
    "Unique gene\u2013drug\u2013cancer\ntemporal profiles"
  ), levels=rev(c(
    "Retrieved PMIDs",
    "Rule-derived\ncandidate rows",
    "LLM-evaluated\nrows",
    "Rows passing\nLLM verification",
    "Unique verified\nPMIDs",
    "Unique gene\u2013drug\u2013cancer\ntemporal profiles"
  ))),
  n    =c(648, 1145, 1145, 208, 164, 36),
  label=c("648 PMIDs","1,145 rows","1,145 rows",
          "208 rows","164 PMIDs","36 profiles"),
  fill_col=c(
    "#A6CEE3",   # light blue — retrieved PMIDs
    "#17324d",   # dark blue — rule-derived
    "#1F78B4",   # medium blue — LLM-evaluated
    "#2f6b4f",   # dark green — verified rows
    "#1a4731",   # darker green — verified PMIDs
    "#FF7F00"    # orange — temporal profiles
  )
) %>%
  mutate(
    inside = n >= 400,
    txt_col= ifelse(n>=400,"white","#17324d")
  )

pA <- ggplot(steps, aes(x=n, y=step, fill=fill_col)) +
  geom_col(width=0.55, show.legend=FALSE,
           color="white", linewidth=0.3) +
  geom_text(aes(
    label   = label,
    x       = ifelse(inside, n*0.96, n+20),
    hjust   = ifelse(inside, 1, 0),
    color   = txt_col),
    size=3, fontface="bold", family="Helvetica",
    show.legend=FALSE) +
  scale_fill_identity() +
  scale_color_identity() +
  # Knowledge graph box — bottom right, no crossing
  annotate("rect",
           xmin=700, xmax=1230, ymin=-0.6, ymax=0.3,
           fill="#f0f4f8", color="#17324d", linewidth=0.5) +
  annotate("text", x=965, y=-0.15,
           label="Knowledge graph output\n417 nodes \u00b7 1,562 edges",
           size=3, fontface="bold", color="#17324d",
           family="Helvetica", hjust=0.5) +
  scale_x_continuous(
    limits=c(0,1300),
    breaks=c(0,250,500,750,1000,1250),
    labels=comma, expand=c(0,0)
  ) +
  coord_cartesian(ylim=c(-0.7, NA), clip="off") +
  labs(
    title    = "A.  Evidence-processing summary",
    subtitle = paste0(
      "EGFR AND erlotinib AND resistance AND NSCLC \u00b7 2015\u20132024\n",
      "A single PMID may yield multiple sentence-level candidate rows."
    ),
    x="Evidence records or profiles", y=NULL
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color="#f1f5f9",linewidth=0.3),
    axis.line.x        = element_line(color="#374151",linewidth=0.4),
    axis.ticks.x       = element_line(color="#374151",linewidth=0.3),
    axis.ticks.length  = unit(3,"pt"),
    plot.title         = element_text(size=10,face="bold",
                                      color="#17324d",margin=margin(b=3)),
    plot.subtitle      = element_text(size=8,color="#6b7280",
                                      margin=margin(b=6),lineheight=1.3),
    axis.text.y        = element_text(size=8.5,face="bold",
                                      color="#17324d",lineheight=1.1),
    axis.text.x        = element_text(size=8.5,color="#6b7280"),
    plot.background    = element_rect(fill="white",color=NA),
    panel.background   = element_rect(fill="white",color=NA),
    plot.margin        = margin(8,12,25,8)
  )

print(pA)

# ── PANEL B — Evidence-type distribution ─────────────────────
# Confirmed: safety/toxicity/background all submitted to LLM
# and all rejected (llm_verified=no)
# Label as "excluded from therapeutic evidence" for clarity

ev_data <- data.frame(
  ev       = c("Efficacy","Resistance","Safety","Toxicity","Background"),
  verified = c(172, 36, 0, 0, 0),
  total    = c(836, 186, 26, 8, 275),
  fill_col = c(COL$green,COL$red,COL$amber,"#d97706",COL$gray),
  therapeutic = c(TRUE,TRUE,FALSE,FALSE,FALSE)
) %>%
  mutate(
    ev=factor(ev,levels=rev(c("Efficacy","Resistance",
                              "Safety","Toxicity","Background"))),
    lab=case_when(
      therapeutic  ~ sprintf("%d verified / %d total\n(%d excluded by LLM)",
                             verified, total, total-verified),
      !therapeutic ~ sprintf("0 retained / %d total\n(excluded from therapeutic evidence)",
                             total)
    )
  )

pB <- ggplot(ev_data, aes(x=total, y=ev, fill=fill_col)) +
  geom_col(width=0.6, alpha=0.25,
           color="white", show.legend=FALSE) +
  geom_col(aes(x=verified), width=0.6, alpha=1.0,
           color="white", show.legend=FALSE) +
  geom_text(aes(x=total+12, label=lab),
            hjust=0, size=2.7, color=COL$navy,
            family="Helvetica", lineheight=1.2) +
  scale_fill_identity() +
  scale_x_continuous(limits=c(0,950),
                     expand=expansion(mult=c(0,0))) +
  labs(
    title    = "B.  Evidence-type distribution",
    subtitle = paste0(
      "Full bar length = all rule-derived candidates\n",
      "Dark overlay = rows passing LLM verification\n",
      "All 208 verified rows are therapeutic: 172 efficacy + 36 resistance"
    ),
    x="Rows", y=NULL
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color="#f1f5f9",linewidth=0.3),
    axis.line.x        = element_line(color="#374151",linewidth=0.4),
    axis.ticks.x       = element_line(color="#374151",linewidth=0.3),
    axis.ticks.length  = unit(3,"pt"),
    plot.title         = element_text(size=10,face="bold",
                                      color=COL$navy,margin=margin(b=2)),
    plot.subtitle      = element_text(size=8,color=COL$gray,
                                      margin=margin(b=6),lineheight=1.3),
    axis.text.y        = element_text(size=9,face="bold",color=COL$navy),
    axis.text.x        = element_text(size=8.5,color=COL$gray),
    plot.background    = element_rect(fill="white",color=NA),
    panel.background   = element_rect(fill="white",color=NA),
    plot.margin        = margin(8,10,8,8)
  )

# ── PANEL C — Canonical cancer contexts ───────────────────────
ct_col <- if("canonical_cancer_type" %in% colnames(df_ver))
  "canonical_cancer_type" else "cancer_type"

ct_df <- df_ver %>%
  rename(ct=all_of(ct_col)) %>%
  filter(!is.na(ct) & ct != "") %>%
  # Sentence case
  mutate(ct=paste0(toupper(substr(ct,1,1)),
                   tolower(substr(ct,2,nchar(ct))))) %>%
  count(ct, sort=TRUE) %>%
  head(10) %>%
  mutate(
    ct  = factor(ct, levels=rev(ct)),
    pct = sprintf("%.1f%%", n/n_rows_ver*100)
  )

pC <- ggplot(ct_df, aes(x=n, y=ct)) +
  geom_col(fill=COL$blue, width=0.65,
           color="white", linewidth=0.2) +
  geom_text(aes(label=paste0(n," (",pct,")")),
            hjust=-0.1, size=3,
            fontface="bold", color=COL$blue,
            family="Helvetica") +
  scale_x_continuous(expand=expansion(mult=c(0,0.3))) +
  labs(
    title    = "C.  Canonical cancer contexts",
    subtitle = paste0(
      "Verified rows \u00b7 n=208\n",
      "Each row assigned one most-specific canonical cancer label\n",
      "91.3% NSCLC reflects query specificity"
    ),
    x="Verified rows", y=NULL
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    panel.grid      = element_blank(),
    axis.line.x     = element_line(color="#374151",linewidth=0.4),
    axis.ticks.x    = element_line(color="#374151",linewidth=0.3),
    axis.ticks.length = unit(3,"pt"),
    plot.title      = element_text(size=10,face="bold",
                                   color=COL$navy,margin=margin(b=2)),
    plot.subtitle   = element_text(size=8,color=COL$gray,
                                   margin=margin(b=6),lineheight=1.3),
    axis.text.y     = element_text(size=8.5,face="bold",color=COL$navy),
    axis.text.x     = element_text(size=8.5,color=COL$gray),
    plot.background = element_rect(fill="white",color=NA),
    panel.background= element_rect(fill="white",color=NA),
    plot.margin     = margin(8,10,8,8)
  )

# ── PANEL D — Gene-drug heatmaps ──────────────────────────────
hm_eff <- df_ver %>%
  filter(!is.na(biomarker) & !is.na(drug_primary)) %>%
  filter(final_evidence_type %in%
           c("efficacy","post_resistance_efficacy")) %>%
  group_by(biomarker, drug_primary) %>%
  summarise(n=n(), .groups="drop")

hm_res <- df_ver %>%
  filter(!is.na(biomarker) & !is.na(drug_primary)) %>%
  filter(final_evidence_type=="resistance" |
           resistance_evidence=="yes") %>%
  group_by(biomarker, drug_primary) %>%
  summarise(n=n(), .groups="drop")

make_hm <- function(df, genes, drugs,
                    fill_high, title_str, subtitle_str) {
  plot_df <- df %>%
    filter(biomarker %in% genes,
           drug_primary %in% drugs) %>%
    complete(biomarker=genes, drug_primary=drugs,
             fill=list(n=0)) %>%
    mutate(
      biomarker    = factor(biomarker,    levels=rev(genes)),
      drug_primary = factor(drug_primary, levels=drugs),
      label        = ifelse(n>0, as.character(n),""),
      txt_col      = ifelse(n>25,"white","#17324d")
    )
  
  ggplot(plot_df, aes(x=drug_primary, y=biomarker, fill=n)) +
    geom_tile(color="white", linewidth=0.5) +
    geom_text(aes(label=label, color=txt_col),
              size=3, fontface="bold",
              family="Helvetica", show.legend=FALSE) +
    scale_color_identity() +
    scale_fill_gradient(low="#f0f4f8", high=fill_high,
                        name="Rows", na.value="#f8fafc") +
    labs(title=title_str, subtitle=subtitle_str,
         x=NULL, y=NULL) +
    theme_minimal(base_family="Helvetica") +
    theme(
      panel.grid        = element_blank(),
      legend.position   = "right",
      legend.key.height = unit(0.7,"cm"),
      legend.text       = element_text(size=8,color=COL$gray),
      legend.title      = element_text(size=8.5,color=COL$navy),
      plot.title        = element_text(size=10,face="bold",
                                       color=COL$navy,margin=margin(b=2)),
      plot.subtitle     = element_text(size=8,color=COL$gray,
                                       margin=margin(b=4),lineheight=1.2),
      axis.text.x       = element_text(size=8.5,face="bold",
                                       color=COL$blue,angle=45,hjust=1),
      axis.text.y       = element_text(size=8.5,face="bold",
                                       color=COL$navy),
      plot.background   = element_rect(fill="white",color=NA),
      panel.background  = element_rect(fill="white",color=NA),
      plot.margin       = margin(4,8,4,8)
    )
}

pD_eff <- make_hm(
  hm_eff, top_genes, top_drugs,
  COL$green,
  "D1.  Verified efficacy evidence",
  sprintf("Top 8 \u00d7 8 matrix \u00b7 %d of %d verified efficacy rows",
          eff_covered, eff_total)
)

pD_res <- make_hm(
  hm_res, top_genes, top_drugs,
  COL$red,
  "D2.  Verified resistance evidence",
  sprintf("Top 8 \u00d7 8 matrix \u00b7 %d of %d verified resistance rows\n\u2020CIP2A: alias for KIAA1524; AP1S1 confirmed in source text",
          res_covered, res_total)
)

pD <- pD_eff + pD_res + plot_layout(ncol=2)

# ── Combine ───────────────────────────────────────────────────
cat("Combining panels...\n")
layout <- "AABB\nCCDD"

fig3 <- (pA + pB + pC + pD) +
  plot_layout(design=layout) +
  plot_annotation(
    title = paste0(
      "Figure 3. Evidence processing and therapeutic landscape ",
      "for the EGFR\u2013erlotinib\u2013NSCLC case study"
    ),
    subtitle = paste0(
      "A, Evidence-processing summary from 648 retrieved PMIDs to 208 verified rows, ",
      "36 temporal profiles, and a 417-node knowledge graph. ",
      "B, Evidence-type distributions before and after LLM verification. ",
      "C, Canonical cancer labels among verified rows. ",
      "D, Gene\u2013drug matrices for verified efficacy and resistance evidence."
    ),
    theme=theme(
      plot.title      = element_text(size=12,face="bold",color=COL$navy,
                                     family="Helvetica",margin=margin(b=5)),
      plot.subtitle   = element_text(size=8,color=COL$gray,
                                     family="Helvetica",lineheight=1.5,
                                     margin=margin(b=12)),
      plot.background = element_rect(fill="white",color=NA),
      plot.margin     = margin(12,10,10,10)
    )
  )

ggsave(file.path(FIGS,"figure3_corpus.pdf"),
       fig3,width=24,height=16,units="cm",device=cairo_pdf)
ggsave(file.path(FIGS,"figure3_corpus.png"),
       fig3,width=24,height=16,units="cm",dpi=300,bg="white")

cat("✅ Figure 3 saved\n")
REOF

Rscript /Volumes/LaCie/megamine_v2/figures/figure3_corpus.R