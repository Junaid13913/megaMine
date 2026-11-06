cat > /Volumes/LaCie/megamine_v2/figures/figure5_modules.R << 'REOF'
cat > /Volumes/LaCie/megamine_v2/figures/figure5_modules.R << 'REOF'
library(ggplot2)
library(dplyr)
library(tidyr)
library(readxl)
library(scales)
library(patchwork)
# install.packages("ggrepel") if needed
library(ggrepel)

DATA <- "/Volumes/LaCie/megamine_v2/data/processed/MEGAMINE_V2_1000_FINAL.xlsx"
FIGS <- "/Volumes/LaCie/megamine_v2/figures"

COL <- list(
  navy="#17324d", blue="#1F78B4", blue_l="#A6CEE3",
  green="#2f6b4f", green_l="#EAF3DE",
  amber="#FF7F00", amber_l="#FDBF6F",
  red="#b91c1c", gray="#6b7280", gray_l="#f1f5f9"
)

cat("Loading data...\n")
df_ver <- read_excel(DATA, sheet="Rows_Verified")
df_trs <- read_excel(DATA, sheet="TrendSummary_Verified")
df_con <- read_excel(DATA, sheet="Contradictions_Verified")
df_tri <- read_excel(DATA, sheet="ClinicalTrials")

# ── PANEL A — Temporal evidence (compact single plot) ─────────
cat("Building Panel A...\n")

egfr_ver <- df_ver %>%
  filter(biomarker=="EGFR", drug_primary=="erlotinib",
         grepl("Non-Small Cell",canonical_cancer_type)) %>%
  mutate(year_bin=case_when(
    year>=2015 & year<=2017 ~ "2015–2017",
    year>=2018 & year<=2020 ~ "2018–2020",
    year>=2021 & year<=2023 ~ "2021–2023",
    year>=2024              ~ "2024+",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(year_bin)) %>%
  group_by(year_bin) %>%
  summarise(
    efficacy_pmids  = n_distinct(pmid[final_evidence_type %in%
                                        c("efficacy","post_resistance_efficacy")]),
    resistance_pmids= n_distinct(pmid[resistance_evidence=="yes"]),
    .groups="drop"
  ) %>%
  mutate(
    year_bin = factor(year_bin,
                      levels=c("2015–2017","2018–2020",
                               "2021–2023","2024+")),
    res_frac = resistance_pmids /
      (efficacy_pmids + resistance_pmids),
    n_label  = paste0("(n=",efficacy_pmids+resistance_pmids,")")
  )

cat("Verified EGFR+erlotinib+NSCLC PMIDs:\n")
print(egfr_ver)

# Grouped bars + resistance fraction line
# Use secondary axis transformation
max_pmids <- max(egfr_ver$efficacy_pmids) * 1.2
scale_fac  <- max_pmids / 0.5  # maps 0-0.5 fraction to 0-max_pmids

egfr_long <- egfr_ver %>%
  select(year_bin, Efficacy=efficacy_pmids,
         Resistance=resistance_pmids) %>%
  pivot_longer(-year_bin,
               names_to="direction", values_to="n") %>%
  mutate(direction=factor(direction,
                          levels=c("Efficacy","Resistance")))

# Fix Panel A — resistance bar color more visible
# Fix Panel D — cleaner labels

# Run in R:

# Panel A fix — use darker pink for resistance bars
# and fix y-axis spacing
pA <- ggplot() +
  geom_col(data=egfr_long,
           aes(x=year_bin, y=n, fill=direction),
           position=position_dodge(0.72), width=0.65,
           color="white", linewidth=0.2) +
  geom_line(data=egfr_ver,
            aes(x=year_bin, y=res_frac*scale_fac, group=1),
            color=COL$red, linewidth=1.3) +
  geom_point(data=egfr_ver,
             aes(x=year_bin, y=res_frac*scale_fac),
             color=COL$red, fill="white",
             size=4, shape=21, stroke=1.5) +
  geom_text(data=egfr_ver,
            aes(x=year_bin, y=res_frac*scale_fac,
                label=sprintf("%.0f%%",res_frac*100)),
            vjust=-1.2, size=3, fontface="bold",
            color=COL$red, family="Helvetica") +
  geom_text(data=egfr_ver %>%
              mutate(n_tot=efficacy_pmids+resistance_pmids),
            aes(x=year_bin, y=-2,
                label=paste0("n=",n_tot)),
            size=2.5, color=COL$gray, family="Helvetica") +
  scale_fill_manual(
    values=c("Efficacy"=COL$green,
             "Resistance"="#c45c6a"),
    name=NULL
  ) +
  scale_y_continuous(
    name="Unique PMIDs",
    limits=c(-3, max_pmids+8),
    expand=c(0,0),
    sec.axis=sec_axis(
      ~./scale_fac,
      name="Resistance evidence fraction",
      labels=percent_format()
    )
  ) +
  scale_x_discrete(expand=expansion(add=0.6)) +
  labs(
    title    = "A.  Temporal evidence profile \u2014 EGFR\u2013erlotinib\u2013NSCLC",
    subtitle = paste0(
      "LLM-verified unique PMIDs \u00b7 bars = PMID counts \u00b7 ",
      "red line = resistance evidence fraction\n",
      "Classified as rising_resistance by prespecified heuristic ",
      "(7.3%\u21923.3%; 2024+ based on n=3, exploratory)"
    ),
    x="Year bin"
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    legend.position="top",
    legend.text=element_text(size=9,face="bold",color=COL$navy),
    panel.grid.major.x=element_blank(),
    panel.grid.major.y=element_line(color=COL$gray_l,linewidth=0.3),
    axis.line.x=element_line(color="#374151",linewidth=0.4),
    axis.ticks.x=element_line(color="#374151",linewidth=0.3),
    axis.ticks.length=unit(3,"pt"),
    axis.title.y.right=element_text(color=COL$red,size=8.5,
                                    margin=margin(l=8)),
    axis.text.y.right=element_text(color=COL$red,size=8.5),
    axis.title.y.left=element_text(size=8.5,color=COL$gray,
                                   margin=margin(r=5)),
    axis.text.y.left=element_text(size=8.5,color=COL$gray),
    axis.text.x=element_text(size=9,face="bold",color=COL$navy),
    plot.title=element_text(size=10,face="bold",
                            color=COL$navy,margin=margin(b=2)),
    plot.subtitle=element_text(size=8,color=COL$gray,
                               margin=margin(b=8),lineheight=1.3),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA),
    plot.margin=margin(8,16,8,8)
  )

print(pA)
# ── PANEL B — Temporal classification ────────────────────────
cat("Building Panel B...\n")

n_total  <- nrow(df_trs)
n_insuff <- sum(df_trs$temporal_trend=="insufficient_data")
n_class  <- n_total - n_insuff

class_df <- df_trs %>%
  filter(temporal_trend!="insufficient_data") %>%
  count(temporal_trend, sort=TRUE) %>%
  mutate(
    trend_label=case_when(
      temporal_trend=="rising_resistance"        ~ "Rising resistance",
      temporal_trend=="stable_efficacy_dominant" ~ "Stable efficacy-dominant",
      temporal_trend=="emerging"                 ~ "Emerging",
      temporal_trend=="conflicted"               ~ "Conflicted",
      TRUE ~ temporal_trend
    ),
    trend_label=factor(trend_label,levels=rev(trend_label)),
    fill_col=case_when(
      temporal_trend=="rising_resistance"        ~ COL$red,
      temporal_trend=="stable_efficacy_dominant" ~ COL$green,
      temporal_trend=="emerging"                 ~ COL$blue,
      temporal_trend=="conflicted"               ~ "#7c3aed",
      TRUE ~ COL$gray
    ),
    pct=sprintf("%.0f%%", n/n_class*100)
  )

pB <- ggplot(class_df,
             aes(x=n, y=trend_label, fill=fill_col)) +
  geom_col(width=0.65, show.legend=FALSE,
           color="white", linewidth=0.2) +
  geom_text(aes(label=paste0(n," (",pct,")")),
            hjust=-0.1, size=3,
            fontface="bold", color=COL$navy,
            family="Helvetica") +
  annotate("rect",
           xmin=0, xmax=8.5,
           ymin=-1.2, ymax=-0.4,
           fill=COL$gray_l, color=COL$gray,
           linewidth=0.4) +
  annotate("text", x=4.25, y=-0.8,
           label=sprintf(
             "%d of %d profiles: insufficient temporal evidence",
             n_insuff, n_total),
           size=2.8, color=COL$gray,
           family="Helvetica", hjust=0.5) +
  scale_fill_identity() +
  scale_x_continuous(breaks=1:8,
                     expand=expansion(mult=c(0,0.4))) +
  coord_cartesian(ylim=c(-1.3,NA), clip="off") +
  labs(
    title    = "B.  Temporal trend classification",
    subtitle = paste0(
      n_class," of ",n_total,
      " triplets classifiable \u00b7 ",
      n_insuff," lacked sufficient evidence across year bins\n",
      "Trend assigned by temporal.py heuristic; ",
      "robustness to minimum-count threshold not tested"
    ),
    x="Triplets", y=NULL
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    panel.grid=element_blank(),
    axis.line.x=element_line(color="#374151",linewidth=0.4),
    axis.ticks.x=element_line(color="#374151",linewidth=0.3),
    axis.ticks.length=unit(3,"pt"),
    plot.title=element_text(size=10,face="bold",
                            color=COL$navy,margin=margin(b=2)),
    plot.subtitle=element_text(size=8,color=COL$gray,
                               margin=margin(b=6),lineheight=1.3),
    axis.text.y=element_text(size=9,face="bold",color=COL$navy),
    axis.text.x=element_text(size=8.5,color=COL$gray),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA),
    plot.margin=margin(8,10,25,8)
  )

# ── PANEL C — Efficacy-resistance landscape ───────────────────
cat("Building Panel C...\n")

# Note: counts are EVIDENCE ROWS not unique PMIDs
con_filt <- df_con %>%
  mutate(
    conflict_score   = as.numeric(conflict_score),
    n_total_papers   = as.numeric(n_total_papers),
    efficacy_papers  = as.numeric(efficacy_papers),
    resistance_papers= as.numeric(resistance_papers)
  ) %>%
  filter(efficacy_papers>=1, resistance_papers>=1) %>%
  mutate(
    flag_label=case_when(
      contradiction_flag=="none"              ~ "Efficacy-dominant",
      contradiction_flag=="watch"             ~ "Watch",
      contradiction_flag=="caution"           ~ "Caution",
      contradiction_flag=="conflict"          ~ "Balanced/conflicted",
      contradiction_flag=="insufficient_data" ~ "Insufficient evidence",
      TRUE ~ contradiction_flag
    ),
    label=paste0(biomarker,"\u2013",drug_primary,
                 "\n",substr(canonical_cancer_type,1,12)),
    show_label=n_total_papers>=10 |
      contradiction_flag %in% c("watch","caution","conflict")
  )

flag_cols <- c(
  "Efficacy-dominant"    = COL$green,
  "Watch"                = "#f59e0b",
  "Caution"              = COL$amber,
  "Balanced/conflicted"  = COL$red,
  "Insufficient evidence"= COL$gray
)

pC <- ggplot(con_filt,
             aes(x=efficacy_papers,
                 y=resistance_papers,
                 size=n_total_papers,
                 fill=flag_label)) +
  geom_abline(slope=1, intercept=0,
              linetype="dashed",
              color=COL$gray, linewidth=0.4) +
  geom_abline(slope=0.25, intercept=0,
              linetype="dotted",
              color="#f59e0b", linewidth=0.5) +
  geom_abline(slope=2/3, intercept=0,
              linetype="dotted",
              color=COL$amber, linewidth=0.5) +
  annotate("text", x=55, y=15,
           label="Resistance fraction = 0.20",
           size=2.2, color="#f59e0b",
           hjust=0, angle=12,
           family="Helvetica") +
  annotate("text", x=12, y=12,
           label="Resistance fraction = 0.40",
           size=2.2, color=COL$amber,
           hjust=0, angle=30,
           family="Helvetica") +
  geom_point(shape=21, stroke=1.0,
             color="white") +
  geom_text_repel(
    data=con_filt %>% filter(show_label),
    aes(label=label),
    size=2.3, color=COL$navy,
    family="Helvetica",
    box.padding=0.4,
    show.legend=FALSE,
    max.overlaps=10
  ) +
  scale_fill_manual(values=flag_cols,
                    name="Evidence status") +
  scale_size_continuous(
    range=c(3,14),
    name="Total evidence rows",
    breaks=c(2,5,10,30,90)
  ) +
  scale_x_continuous(expand=expansion(mult=c(0.05,0.15))) +
  scale_y_continuous(expand=expansion(mult=c(0.05,0.25))) +
  labs(
    title    = "C.  Efficacy\u2013resistance evidence landscape",
    subtitle = paste0(
      "Triplets with \u22651 efficacy AND \u22651 resistance evidence row\n",
      "Axes = evidence rows (not unique PMIDs) \u00b7 ",
      "dotted lines = exploratory heuristic thresholds\n",
      "Dashed diagonal = equal evidence both sides"
    ),
    x="Efficacy evidence rows",
    y="Resistance evidence rows"
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    legend.position  = "right",
    legend.text      = element_text(size=8,color=COL$navy),
    legend.title     = element_text(size=8.5,face="bold",
                                    color=COL$navy),
    panel.grid       = element_line(color=COL$gray_l,linewidth=0.3),
    axis.line.x      = element_line(color="#374151",linewidth=0.4),
    axis.line.y      = element_line(color="#374151",linewidth=0.4),
    axis.ticks       = element_line(color="#374151",linewidth=0.3),
    axis.ticks.length= unit(3,"pt"),
    plot.title       = element_text(size=10,face="bold",
                                    color=COL$navy,margin=margin(b=2)),
    plot.subtitle    = element_text(size=8,color=COL$gray,
                                    margin=margin(b=6),lineheight=1.3),
    axis.text        = element_text(size=8.5,color=COL$gray),
    plot.background  = element_rect(fill="white",color=NA),
    panel.background = element_rect(fill="white",color=NA),
    plot.margin      = margin(8,10,8,8)
  )

# ── PANEL D — ClinicalTrials selected pairs ───────────────────
cat("Building Panel D...\n")

# Fix Panel D — shorter labels, more space
tri_clean <- df_tri %>%
  mutate(
    phase_num=case_when(
      highest_trial_phase=="Phase4" ~ 4,
      highest_trial_phase=="Phase3" ~ 3,
      highest_trial_phase=="Phase2" ~ 2,
      highest_trial_phase=="Phase1" ~ 1,
      TRUE ~ NA_real_
    ),
    lit_res   = as.numeric(literature_resistance_ratio),
    terminated= has_terminated_trial=="yes"
  ) %>%
  filter(!is.na(phase_num), !is.na(lit_res)) %>%
  arrange(desc(lit_res), desc(phase_num)) %>%
  slice_head(n=8) %>%
  mutate(
    # Shorter labels
    label=paste0(drug," / ",
                 case_when(
                   grepl("Non-Small Cell",cancer_type) ~ "NSCLC",
                   grepl("Ovarian",cancer_type)        ~ "Ovarian Ca.",
                   grepl("Small Cell",cancer_type)     ~ "SCLC",
                   grepl("Lung Adeno",cancer_type)     ~ "Lung Adeno.",
                   TRUE ~ substr(cancer_type,1,10)
                 )),
    label=factor(label,levels=rev(label)),
    phase_col=case_when(
      phase_num==4 ~ COL$navy,
      phase_num==3 ~ COL$blue,
      phase_num==2 ~ COL$blue_l,
      TRUE         ~ COL$gray
    ),
    res_col=case_when(
      lit_res >= 0.40 ~ COL$red,
      lit_res >= 0.20 ~ COL$amber,
      TRUE            ~ COL$green
    )
  )

p_phase2 <- ggplot(tri_clean, aes(x=phase_num, y=label)) +
  geom_segment(aes(x=0.5, xend=phase_num, yend=label),
               color=COL$gray_l, linewidth=1.5) +
  geom_point(aes(fill=phase_col),
             size=7, shape=21, stroke=1.0,
             color="white", show.legend=FALSE) +
  geom_text(aes(label=paste0("P",phase_num,
                             ifelse(terminated,"\u26a0",""))),
            size=2.8, fontface="bold",
            color="white", family="Helvetica") +
  scale_fill_identity() +
  scale_x_continuous(limits=c(0.3,4.7),
                     breaks=1:4,
                     labels=paste0("P",1:4)) +
  labs(subtitle="Highest trial phase\n\u26a0=terminated/withdrawn",
       x=NULL, y=NULL) +
  theme_minimal(base_family="Helvetica") +
  theme(
    panel.grid=element_blank(),
    axis.line.x=element_line(color="#374151",linewidth=0.4),
    axis.ticks.x=element_line(color="#374151",linewidth=0.3),
    axis.ticks.length=unit(3,"pt"),
    axis.text.y=element_text(size=8.5,face="bold",
                             color=COL$navy),
    axis.text.x=element_text(size=8,color=COL$gray),
    plot.subtitle=element_text(size=8,color=COL$gray,
                               margin=margin(b=4),lineheight=1.2),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA),
    plot.margin=margin(4,4,4,8)
  )

p_litres2 <- ggplot(tri_clean, aes(x=lit_res, y=label)) +
  geom_segment(aes(x=0, xend=lit_res, yend=label),
               color=COL$gray_l, linewidth=1.5) +
  geom_point(aes(fill=res_col),
             size=7, shape=21, stroke=1.0,
             color="white", show.legend=FALSE) +
  geom_text(aes(label=sprintf("%.2f",lit_res)),
            size=2.5, fontface="bold",
            color="white", family="Helvetica") +
  geom_vline(xintercept=0.20, linetype="dotted",
             color="#f59e0b", linewidth=0.6) +
  geom_vline(xintercept=0.40, linetype="dashed",
             color=COL$amber, linewidth=0.6) +
  scale_fill_identity() +
  scale_x_continuous(limits=c(0,0.65),
                     breaks=seq(0,0.6,0.2)) +
  labs(
    subtitle="Literature resistance fraction\nGreen<0.20 \u00b7 Amber 0.20\u20130.40 \u00b7 Red>0.40",
    x=NULL, y=NULL
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    panel.grid=element_blank(),
    axis.line.x=element_line(color="#374151",linewidth=0.4),
    axis.ticks.x=element_line(color="#374151",linewidth=0.3),
    axis.ticks.length=unit(3,"pt"),
    axis.text.y=element_blank(),
    axis.text.x=element_text(size=8,color=COL$gray),
    plot.subtitle=element_text(size=8,color=COL$gray,
                               margin=margin(b=4),lineheight=1.2),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA),
    plot.margin=margin(4,8,4,4)
  )

pD2 <- wrap_elements(
  (p_phase2 + p_litres2) +
    plot_layout(widths=c(1,0.75)) +
    plot_annotation(
      title="D.  ClinicalTrials.gov linkage",
      subtitle=paste0(
        "8 pairs by highest resistance fraction \u00b7 ",
        "Concordance not shown (7/23 unverified)"
      ),
      theme=theme(
        plot.title=element_text(size=10,face="bold",
                                color=COL$navy,margin=margin(b=2)),
        plot.subtitle=element_text(size=8,color=COL$gray,
                                   lineheight=1.3,margin=margin(b=4)),
        plot.background=element_rect(fill="white",color=NA)
      )
    )
)

# Regenerate full figure with fixed panels
fig5_fix <- wrap_plots(pA, pB, pC, pD2,
                       design="AB\nCD") +
  plot_annotation(
    title=paste0(
      "Figure 5. Evidence dynamics and clinical context \u2014 ",
      "temporal tracking, contradiction detection, and trial linkage"
    ),
    subtitle=paste0(
      "A, Temporal evidence profile for EGFR\u2013erlotinib\u2013NSCLC. ",
      "B, Classification of 10 evidence-sufficient temporal profiles. ",
      "C, Efficacy\u2013resistance landscape. ",
      "D, ClinicalTrials.gov linkage for 8 drug\u2013cancer pairs."
    ),
    theme=theme(
      plot.title=element_text(size=12,face="bold",color=COL$navy,
                              family="Helvetica",margin=margin(b=5)),
      plot.subtitle=element_text(size=8,color=COL$gray,
                                 family="Helvetica",lineheight=1.5,
                                 margin=margin(b=12)),
      plot.background=element_rect(fill="white",color=NA),
      plot.margin=margin(12,10,10,10)
    )
  )

ggsave("/Volumes/LaCie/megamine_v2/figures/figure5_modules.pdf",
       fig5_fix,width=24,height=16,units="cm",device=cairo_pdf)
ggsave("/Volumes/LaCie/megamine_v2/figures/figure5_modules.png",
       fig5_fix,width=24,height=16,units="cm",dpi=300,bg="white")
cat("✅ Figure 5 fixed\n")