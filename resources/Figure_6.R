# Run in R — fixed Figure 6

library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
library(patchwork)

FIGS <- "/Volumes/LaCie/megamine_v2/figures"
COL  <- list(
  navy="#17324d", blue="#1F78B4", blue_l="#A6CEE3",
  green="#2f6b4f", amber="#FF7F00", red="#b91c1c",
  gray="#6b7280", gray_l="#f1f5f9"
)

# ── PANEL A ───────────────────────────────────────────────────
variants <- data.frame(
  gene     = c("TP53","ROS1","NF1","NF1","PDGFRA"),
  variant  = c("p.Q331*","p.Y982F","p.E1947*",
               "p.E1832*","p.E217V"),
  vaf      = c(0.345,0.255,0.196,0.163,0.060),
  clonality= c("Clonal","Clonal","Subclonal",
               "Subclonal","Subclonal"),
  candidates=c(3,5,6,6,7),
  verified  =c(1,1,0,0,0),
  evidence  =c("Cross-cancer","Same-cancer",
               "None","None","None")
) %>%
  mutate(
    gene_var=paste0(gene," ",variant),
    gene_var=factor(gene_var, levels=rev(gene_var)),
    ev_col=case_when(
      evidence=="Same-cancer"  ~ COL$green,
      evidence=="Cross-cancer" ~ COL$blue,
      TRUE                     ~ COL$gray
    ),
    clon_shape=ifelse(clonality=="Clonal",16,1)
  )

# Evidence color legend data
ev_leg <- data.frame(
  x=c(0.55,0.55,0.55),
  y=c(1.5,2.5,3.5),
  col=c(COL$green,COL$blue,COL$gray),
  lab=c("Same-cancer evidence",
        "Cross-cancer evidence",
        "No verified evidence")
)

pA <- ggplot(variants,
             aes(x=vaf, y=gene_var, fill=ev_col)) +
  geom_col(width=0.65, color="white",
           linewidth=0.2, show.legend=FALSE) +
  geom_point(aes(x=vaf+0.005,
                 shape=clonality),
             size=3, color=COL$navy,
             show.legend=TRUE) +
  geom_text(aes(x=vaf+0.015,
                label=sprintf("%.1f%% · %d/%d verified",
                              vaf*100,verified,candidates)),
            hjust=0, size=2.5,
            color=COL$navy, family="Helvetica") +
  # Evidence color legend
  annotate("point",x=0.60,y=c(1.5,2.5,3.5),
           color=c(COL$gray,COL$blue,COL$green),
           size=3,shape=15) +
  annotate("text",x=0.63,y=c(1.5,2.5,3.5),
           label=c("No evidence","Cross-cancer","Same-cancer"),
           hjust=0,size=2.3,color=COL$navy,
           family="Helvetica") +
  scale_fill_identity() +
  scale_shape_manual(
    values=c("Clonal"=16,"Subclonal"=1),
    name="Clonality"
  ) +
  scale_x_continuous(limits=c(0,0.95),
                     labels=percent_format(),
                     expand=c(0,0)) +
  labs(
    title    = "A.  Somatic variant landscape",
    subtitle = paste0(
      "TCGA-LUAD case \u00b7 5 selected somatic variants\n",
      "VAF = variant allele frequency \u00b7 ",
      "filled/open circle = clonal/subclonal"
    ),
    x="Variant allele frequency (VAF)", y=NULL
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    legend.position="top",
    legend.text=element_text(size=9,color=COL$navy,face="bold"),
    panel.grid.major.y=element_blank(),
    panel.grid.major.x=element_line(color=COL$gray_l,linewidth=0.3),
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
    plot.margin=margin(8,10,8,8)
  )

# ── PANEL B ───────────────────────────────────────────────────
# Stacked bars with clear segment labels
funnel_df <- variants %>%
  select(gene_var,candidates,verified) %>%
  mutate(
    rejected=candidates-verified,
    gene_var=factor(gene_var,levels=levels(variants$gene_var))
  ) %>%
  pivot_longer(cols=c(rejected,verified),
               names_to="stage",values_to="n") %>%
  mutate(
    stage=factor(stage,levels=c("rejected","verified")),
    fill_col=ifelse(stage=="verified",COL$green,"#ef4444")
  ) %>%
  group_by(gene_var) %>%
  mutate(
    xmax=cumsum(n),
    xmin=lag(cumsum(n),default=0),
    xmid=(xmin+xmax)/2
  ) %>%
  ungroup()

pB <- ggplot(funnel_df,
             aes(xmin=xmin,xmax=xmax,
                 ymin=as.numeric(gene_var)-0.325,
                 ymax=as.numeric(gene_var)+0.325,
                 fill=fill_col)) +
  geom_rect(color="white",linewidth=0.3,
            show.legend=FALSE) +
  geom_text(aes(x=xmid, y=as.numeric(gene_var),
                label=ifelse(n>0,
                             paste0(n,"\n",stage),""),
                color=ifelse(fill_col==COL$green,
                             "white","white")),
            size=2.3, fontface="bold",
            family="Helvetica",lineheight=1.1,
            show.legend=FALSE) +
  scale_fill_identity() +
  scale_color_identity() +
  scale_x_continuous(breaks=0:10,
                     expand=expansion(mult=c(0,0.05))) +
  scale_y_continuous(
    breaks=seq_along(levels(variants$gene_var)),
    labels=levels(variants$gene_var)
  ) +
  labs(
    title    = "B.  LLM verification per variant",
    subtitle = paste0(
      "Red = rejected by LLM gate \u00b7 Green = passed\n",
      "27 total candidates \u2192 2 verified (7.4%)"
    ),
    x="Evidence records", y=NULL
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    panel.grid.major.y=element_blank(),
    panel.grid.major.x=element_line(color=COL$gray_l,linewidth=0.3),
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
    plot.margin=margin(8,10,8,8)
  )

# ── PANEL C ───────────────────────────────────────────────────
# Score = specificity_weight × study_design_multiplier
# gene-level weight = 0.45
# case_report multiplier = 4.5 → 0.45 × 4.5 = 2.025
# study design "—" multiplier = 4.5 (default) → 0.45 × 4.5 = 2.025

ev_cards <- data.frame(
  label    = c("ROS1 gene-level\nevidence \u2192 crizotinib",
               "TP53 gene-level\nevidence \u2192 cisplatin\u2020"),
  drug     = c("crizotinib","cisplatin"),
  context  = c("Same-cancer (NSCLC)","Cross-cancer"),
  specificity=c("Gene level (w=0.45)","Gene level (w=0.45)"),
  study    = c("Case report","Experimental\n(verify label\u2020)"),
  pmid     = c("39716454","39949474"),
  score    = c(2.025, 2.025),
  score_calc=c("0.45 \u00d7 4.5","0.45 \u00d7 4.5"),
  ctx_col  = c(COL$green, COL$blue)
) %>%
  mutate(label=factor(label,levels=rev(label)))

pC <- ggplot(ev_cards, aes(y=label)) +
  geom_col(aes(x=score, fill=ctx_col),
           width=0.55, color="white",
           linewidth=0.2, show.legend=FALSE) +
  geom_point(aes(x=0.08, color=ctx_col),
             size=4, show.legend=FALSE) +
  geom_text(aes(x=score+0.05,
                label=paste0(drug,
                             "\n",study,
                             "\nPMID:",pmid,
                             "\nScore: ",score_calc,
                             "=",score)),
            hjust=0, size=2.3,
            color=COL$navy, family="Helvetica",
            lineheight=1.2) +
  geom_text(aes(x=score/2,
                label=sprintf("%.3f",score)),
            size=2.8, fontface="bold",
            color="white", family="Helvetica") +
  scale_fill_identity() +
  scale_color_identity() +
  scale_x_continuous(limits=c(0,4.2),
                     expand=c(0,0)) +
  labs(
    title    = "C.  Verified gene-level therapeutic evidence",
    subtitle = paste0(
      "2 verified rows \u00b7 both gene-level only (no exact allele match)\n",
      "Score = specificity weight (0.45) \u00d7 study-design multiplier (4.5)\n",
      "\u2020TP53\u2013cisplatin: experimental context; ",
      "evidence label should be verified manually"
    ),
    x="Priority score", y=NULL
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    panel.grid.major.y=element_blank(),
    panel.grid.major.x=element_line(color=COL$gray_l,linewidth=0.3),
    axis.line.x=element_line(color="#374151",linewidth=0.4),
    axis.ticks.x=element_line(color="#374151",linewidth=0.3),
    axis.ticks.length=unit(3,"pt"),
    plot.title=element_text(size=10,face="bold",
                            color=COL$navy,margin=margin(b=2)),
    plot.subtitle=element_text(size=8,color=COL$gray,
                               margin=margin(b=6),lineheight=1.3),
    axis.text.y=element_text(size=9,face="bold",color=COL$navy,
                             lineheight=1.1),
    axis.text.x=element_text(size=8.5,color=COL$gray),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA),
    plot.margin=margin(8,10,8,8)
  )

# ── PANEL D ───────────────────────────────────────────────────
tier_df <- data.frame(
  tier=factor(c("Tier 1\nExact alteration",
                "Tier 2\nAlteration class",
                "Tier 3\nGene level"),
              levels=c("Tier 1\nExact alteration",
                       "Tier 2\nAlteration class",
                       "Tier 3\nGene level")),
  weight   = c(1.00,0.75,0.45),
  this_case= c(0,0,2),
  fill_col = c(COL$navy,COL$blue,COL$blue_l)
)

pD <- ggplot(tier_df,
             aes(x=tier,y=weight,fill=fill_col)) +
  geom_col(width=0.6,color="white",
           linewidth=0.3,show.legend=FALSE) +
  geom_text(aes(label=paste0("w=",weight)),
            vjust=-0.5,size=3,
            fontface="bold",color=COL$navy,
            family="Helvetica") +
  geom_point(aes(y=weight*0.5,
                 size=ifelse(this_case>0,4,2)),
             fill="white",shape=21,stroke=1.5,
             color=ifelse(tier_df$this_case>0,
                          COL$green,COL$gray),
             show.legend=FALSE) +
  geom_text(aes(y=weight*0.5,
                label=ifelse(this_case>0,
                             paste0(this_case,"\nverified"),"0")),
            size=2.3,color=COL$navy,
            family="Helvetica",lineheight=1.1) +
  scale_fill_identity() +
  scale_size_identity() +
  scale_y_continuous(limits=c(0,1.15),
                     breaks=seq(0,1,0.25),
                     expand=c(0,0)) +
  labs(
    title    = "D.  Three-tier specificity weighting",
    subtitle = paste0(
      "Evidence graded by alteration proximity\n",
      "This case: 0 exact \u00b7 0 class-level \u00b7 2 gene-level\n",
      "Gene-level evidence down-weighted to 0.45"
    ),
    x=NULL, y="Specificity weight"
  ) +
  theme_minimal(base_family="Helvetica") +
  theme(
    panel.grid.major.x=element_blank(),
    panel.grid.major.y=element_line(color=COL$gray_l,linewidth=0.3),
    axis.line.x=element_line(color="#374151",linewidth=0.4),
    axis.ticks.x=element_line(color="#374151",linewidth=0.3),
    axis.ticks.length=unit(3,"pt"),
    plot.title=element_text(size=10,face="bold",
                            color=COL$navy,margin=margin(b=2)),
    plot.subtitle=element_text(size=8,color=COL$gray,
                               margin=margin(b=6),lineheight=1.3),
    axis.text.x=element_text(size=9,face="bold",color=COL$navy,
                             lineheight=1.1),
    axis.text.y=element_text(size=8.5,color=COL$gray),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA),
    plot.margin=margin(8,10,8,8)
  )

# ── Combine ───────────────────────────────────────────────────
fig6 <- (pA+pB+pC+pD) +
  plot_layout(design="AB\nCD") +
  plot_annotation(
    title=paste0(
      "Figure 6. Patient-level MAF evidence prioritization ",
      "in a TCGA-LUAD case study"
    ),
    subtitle=paste0(
      "A, Selected somatic variants with VAF and evidence status. ",
      "B, LLM verification funnel per variant. ",
      "C, Verified gene-level therapeutic evidence with priority scores. ",
      "D, Three-tier specificity weighting applied to this case.\n",
      "Research evidence prioritization only; ",
      "not a clinical recommendation. ",
      "TCGA-LUAD public de-identified data."
    ),
    theme=theme(
      plot.title=element_text(size=11,face="bold",color=COL$navy,
                              family="Helvetica",margin=margin(b=4)),
      plot.subtitle=element_text(size=8,color=COL$gray,
                                 family="Helvetica",lineheight=1.5,
                                 margin=margin(b=10)),
      plot.background=element_rect(fill="white",color=NA),
      plot.margin=margin(12,10,10,10)
    )
  )

ggsave(file.path(FIGS,"figure6_maf.pdf"),
       fig6,width=22,height=14,units="cm",device=cairo_pdf)
ggsave(file.path(FIGS,"figure6_maf.png"),
       fig6,width=22,height=14,units="cm",dpi=300,bg="white")
cat("✅ Figure 6 saved\n")