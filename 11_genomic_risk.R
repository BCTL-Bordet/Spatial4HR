# 11_genomic_risk.R
# Figure: Spatial4HR+ survival, genomic risk and stromal pathways
# Panels: 6a RFS; 6b 70-gene score; 6c GGI; 6d PAM50 composition;
#         6e 70-gene risk composition; 6f low-risk RFS; 6g stroma GSVA.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(survival)
  library(survminer)
  library(ggpubr)
  library(FSA)
  library(scales)
  library(AIMS)
  library(genefu)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(GSEABase)
  library(GSVA)
  library(limma)
  library(pheatmap)
  library(tibble)
})

# ---- Paths and palette --------------------------------------------------------
# Change data_dir if running elsewhere; no user-specific absolute paths required.
data_dir <- "~/Desktop/final_scripts/00_data"
out_dir  <- "~/Desktop/final_scripts/Fig6_revised"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

subtype_levels <- c("EnR", "SF", "PI", "HL")
subtype_colors <- c(EnR = "#8CBF40", SF = "#E46B71",
                    PI = "#38A7B0", HL = "#8C6BB1")

# ---- Load input data ----------------------------------------------------------
ductal_meta <- read.delim(file.path(data_dir, "Spatial4HR_sample_metadata.txt"))
ductal_meta$ductal_subtype <- factor(ductal_meta$ductal_subtype,
                                     levels = subtype_levels)
stopifnot(!anyDuplicated(ductal_meta$name))

# Count-based pseudobulk (for AIMS), and log-normalized pseudobulk (for genefu).
expression_matrix <- readRDS(file.path(data_dir, "pb_ductals_not_norm.RDS"))
counts_ductal <- readRDS(file.path(data_dir, "ductal_pb_rpm_log.RDS"))

# ---- Figure 6a: RFS by spatial subtype (original panel, unchanged) -----------
km_fit_6a <- survfit(Surv(time / 365, status) ~ ductal_subtype,
                     data = ductal_meta)
p_6a <- ggsurvplot(
  km_fit_6a, data = ductal_meta,
  risk.table = TRUE, risk.table.height = 0.25,
  risk.table.y.text = TRUE, risk.table.y.text.col = TRUE,
  pval = TRUE, conf.int = FALSE,
  xlab = "Time (years)", ylab = "Survival Probability",
  title = "Kaplan–Meier Survival Curves by Spatial Subtypes",
  legend.title = "Spatial Subtype", legend.labs = subtype_levels,
  palette = unname(subtype_colors[subtype_levels]), break.time.by = 3
)
print(p_6a)
# ggsurvplot returns a composite with a risk table; print to PDF explicitly.
pdf(file.path(out_dir, "Fig6a_RFS_by_spatial_subtype.pdf"), width = 7, height = 7)
print(p_6a)
dev.off()

# ---- Genomic scores needed for panels 6b, 6c and 6e --------------------------
# Map gene symbols to Entrez identifiers for genefu. Preserve input feature order.
hs <- org.Hs.eg.db
annotation <- AnnotationDbi::select(
  hs, keys = rownames(counts_ductal), columns = c("ENTREZID", "SYMBOL"),
  keytype = "SYMBOL"
)
annotation <- annotation[!is.na(annotation$ENTREZID) &
                           !is.na(annotation$SYMBOL), c("SYMBOL", "ENTREZID")]
annotation <- annotation[!duplicated(annotation$SYMBOL), , drop = FALSE]
colnames(annotation) <- c("name", "EntrezGene.ID")
rownames(annotation) <- annotation$name

# Original genefu scoring methods used in your GitHub/revision scripts.
data("sig.ggi")
ggi_calc <- ggi(data = t(as.matrix(counts_ductal)), annot = annotation,
                do.mapping = TRUE)
score_ggi <- ggi_calc$score

data("sig.gene70")
gene70_res <- gene70(data = t(as.matrix(counts_ductal)), annot = annotation,
                      do.mapping = TRUE)
score_gene70 <- gene70_res$score
risk_gene70 <- gene70_res$risk

# Match on explicit sample IDs (never rely on vector order).
stopifnot(!is.null(names(score_ggi)), !is.null(names(score_gene70)),
          !is.null(names(risk_gene70)))
common_samples <- Reduce(intersect, list(names(score_gene70),
                                          names(score_ggi),
                                          names(risk_gene70)))
score_df <- data.frame(
  name = common_samples,
  Gene70 = as.numeric(score_gene70[common_samples]),
  GGI = as.numeric(score_ggi[common_samples]),
  Gene70_risk = as.numeric(risk_gene70[common_samples])
) %>% left_join(ductal_meta, by = "name")

# Shared figure conventions.
comparisons <- combn(subtype_levels, 2, simplify = FALSE)

# Pairwise two-sided Wilcoxon rank-sum tests, with BH correction separately
# for the six comparisons within each genomic score (Figures 6b and 6c).
prepare_pvalues <- function(data, variable, offset, step) {
  results <- lapply(comparisons, function(groups) {
    x <- data[[variable]][data$ductal_subtype %in% groups[1]]
    y <- data[[variable]][data$ductal_subtype %in% groups[2]]
    data.frame(
      group1 = groups[1],
      group2 = groups[2],
      p = wilcox.test(x, y, alternative = "two.sided", paired = FALSE)$p.value
    )
  }) %>% bind_rows()
  results$p.adj <- p.adjust(results$p, method = "BH")
  results$p.adj.signif <- case_when(
    results$p.adj < 0.0001 ~ "****",
    results$p.adj < 0.001  ~ "***",
    results$p.adj < 0.01   ~ "**",
    results$p.adj < 0.05   ~ "*",
    TRUE                  ~ "ns"
  )
  results$y.position <- seq(
    max(data[[variable]], na.rm = TRUE) + offset,
    by = step, length.out = nrow(results)
  )
  results
}

# ---- Figure 6b: 70-gene score across Spatial4HR+ subtypes --------------------
subtype_score_df <- score_df %>%
  filter(!is.na(ductal_subtype), !is.na(Gene70))
kw_gene70_subtype <- kruskal.test(Gene70 ~ ductal_subtype,
                                  data = subtype_score_df)
dunn_gene70_subtype <- FSA::dunnTest(Gene70 ~ ductal_subtype,
                                     data = subtype_score_df, method = "bh")
print(kw_gene70_subtype)
print(dunn_gene70_subtype)

p_gene70 <- prepare_pvalues(subtype_score_df, "Gene70", offset = 0.04, step = 0.095)
print(p_gene70, digits = 10)

p_gene70_subtype <- ggplot(
  subtype_score_df, aes(x = ductal_subtype, y = Gene70,
                        fill = ductal_subtype)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.65, size = 2) +
  # Significance labels use BH-adjusted Wilcoxon P values, not Dunn P values.
  stat_pvalue_manual(p_gene70, label = "p.adj.signif",
                     tip.length = 0.01, inherit.aes = FALSE) +
  scale_fill_manual(values = subtype_colors) +
  labs(x = "Spatial4HR+ subtype", y = "70-gene score") +
  theme_classic(base_size = 14) + theme(legend.position = "none")
print(p_gene70_subtype)


# ---- Figure 6c: GGI across Spatial4HR+ subtypes ------------------------------
ggi_subtype_df <- score_df %>%
  filter(!is.na(ductal_subtype), !is.na(GGI))
kw_ggi_subtype <- kruskal.test(GGI ~ ductal_subtype,
                               data = ggi_subtype_df)
dunn_ggi_subtype <- FSA::dunnTest(GGI ~ ductal_subtype,
                                  data = ggi_subtype_df, method = "bh")
print(kw_ggi_subtype)
print(dunn_ggi_subtype)

p_ggi <- prepare_pvalues(ggi_subtype_df, "GGI", offset = 0.15, step = 0.45)
print(p_ggi, digits = 10)

p_ggi_subtype <- ggplot(
  ggi_subtype_df, aes(x = ductal_subtype, y = GGI,
                      fill = ductal_subtype)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.65, size = 2) +
  stat_pvalue_manual(p_ggi, label = "p.adj.signif",
                     tip.length = 0.01, inherit.aes = FALSE) +
  scale_fill_manual(values = subtype_colors) +
  labs(x = "Spatial4HR+ subtype", y = "Genomic Grade Index") +
  theme_classic(base_size = 14) + theme(legend.position = "none")
print(p_ggi_subtype)
ggsave(file.path(out_dir, "Fig6c_GGI_by_subtype.pdf"),
       p_ggi_subtype, width = 4.25, height = 5, units = "in", bg = "white")

# ---- Figure 6d: PAM50 subtype composition (AIMS) -----------------------------
# Align Entrez IDs to the expression matrix *by gene symbol*, not by lookup order.
annotation_pam <- AnnotationDbi::select(
  hs, keys = rownames(expression_matrix), columns = c("ENTREZID", "SYMBOL"),
  keytype = "SYMBOL"
)
annotation_pam <- annotation_pam[
  !is.na(annotation_pam$SYMBOL) & !is.na(annotation_pam$ENTREZID),
  c("SYMBOL", "ENTREZID")
]
annotation_pam <- annotation_pam[!duplicated(annotation_pam$SYMBOL), , drop = FALSE]
pam_entrez <- annotation_pam$ENTREZID[
  match(rownames(expression_matrix), annotation_pam$SYMBOL)
]
pam_keep <- !is.na(pam_entrez)
matrice2 <- as.matrix(expression_matrix[pam_keep, , drop = FALSE])
pam50_aims <- applyAIMS(matrice2, pam_entrez[pam_keep])
pam50class <- pam50_aims$cl

# Depending on AIMS version, class labels can be a named vector or 1-col object.
if (is.matrix(pam50class) || is.data.frame(pam50class)) {
  stopifnot(ncol(pam50class) == 1L)
  pam_ids <- rownames(pam50class)
  pam_labels <- as.character(pam50class[, 1])
} else {
  pam_ids <- names(pam50class)
  pam_labels <- as.character(pam50class)
}
if (is.null(pam_ids)) {
  stopifnot(length(pam_labels) == ncol(matrice2))
  pam_ids <- colnames(matrice2)
}
pam50_df <- data.frame(name = pam_ids, PAM50 = pam_labels) %>%
  left_join(ductal_meta, by = "name") %>%
  filter(!is.na(ductal_subtype), !is.na(PAM50))

pam50_tab <- table(pam50_df$ductal_subtype, pam50_df$PAM50)
chi_pam <- suppressWarnings(chisq.test(pam50_tab))
if (any(chi_pam$expected < 5)) {
  set.seed(123)
  pam50_test <- fisher.test(pam50_tab, simulate.p.value = TRUE, B = 100000)
} else {
  pam50_test <- chi_pam
}
print(pam50_test)

pam50_colors <- c(
  LumA = "#F2D86D", LumB = "#82AEEB", Her2 = "#96D4AC",
  Basal = "#E48A87", Normal = "#BDBDBD",
  "claudin-low" = "#A569BD", NC = "#999999"
)
pam50_comp <- pam50_df %>%
  count(ductal_subtype, PAM50, name = "n") %>%
  group_by(ductal_subtype) %>%
  mutate(proportion = n / sum(n)) %>% ungroup()

p_pam50 <- ggplot(pam50_comp,
                  aes(x = ductal_subtype, y = proportion, fill = PAM50)) +
  geom_col(width = 0.72, color = "black") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 1)) +
  scale_fill_manual(values = pam50_colors,
                    breaks = c("LumA", "LumB", "Her2", "Basal", "Normal",
                               "claudin-low", "NC"), name = "PAM50") +
  labs(x = "Spatial4HR+ subtype", y = "Composition (%)") +
  theme_classic(base_size = 14)
print(p_pam50)
ggsave(file.path(out_dir, "Fig6d_PAM50_composition.pdf"),
       p_pam50, width = 5.5, height = 5)

# ---- Figure 6e: 70-gene low/high-risk composition ----------------------------
gene70_risk_df <- score_df %>%
  filter(!is.na(ductal_subtype), !is.na(Gene70_risk)) %>%
  mutate(risk_cat = case_when(
    Gene70_risk >= 1 ~ "High",
    Gene70_risk <= 0 ~ "Low",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(risk_cat))

gene70_comp <- gene70_risk_df %>%
  count(ductal_subtype, risk_cat, name = "n") %>%
  group_by(ductal_subtype) %>%
  mutate(proportion = n / sum(n)) %>% ungroup()
gene70_comp$risk_cat <- factor(gene70_comp$risk_cat,
                                levels = c("Low", "High"))
risk_colors <- c(Low = "#FFDCDB", High = "#800f2f")

p_gene70_risk <- ggplot(
  gene70_comp, aes(x = ductal_subtype, y = proportion, fill = risk_cat)
) +
  geom_col(width = 0.72, color = "black") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 1)) +
  scale_fill_manual(values = risk_colors, name = "70-gene risk") +
  labs(x = "Spatial4HR+ subtype", y = "Composition (%)") +
  theme_classic(base_size = 14)
print(p_gene70_risk)
ggsave(file.path(out_dir, "Fig6e_Gene70_risk_composition.pdf"),
       p_gene70_risk, width = 5, height = 5)

# ---- Figure 6f: EnR vs SF, MammaPrint low-risk RFS (original Fig 6d) ---------
# Reuse the same genefu risk call that generated panel 6e.
mp_lowrisk <- gene70_risk_df %>%
  filter(risk_cat == "Low", ductal_subtype %in% c("EnR", "SF")) %>%
  distinct(name)
km_df <- ductal_meta %>%
  inner_join(mp_lowrisk, by = "name") %>%
  mutate(ductal_subtype = factor(as.character(ductal_subtype),
                                  levels = c("EnR", "SF")))
stopifnot(nrow(km_df) > 0, n_distinct(km_df$ductal_subtype) == 2)
fit_6f <- survfit(Surv(time / 365.25, status) ~ ductal_subtype,
                  data = km_df)
p_6f <- ggsurvplot(
  fit_6f, data = km_df,
  risk.table = TRUE, risk.table.height = 0.25,
  risk.table.y.text = TRUE, risk.table.y.text.col = TRUE,
  pval = TRUE, conf.int = FALSE,
  xlab = "Time (years)", ylab = "Relapse-free survival probability",
  legend.title = "Spatial program\n(MammaPrint low-risk)",
  legend.labs = c("EnR", "SF"),
  palette = subtype_colors[c("EnR", "SF")],
  break.time.by = 3, ggtheme = theme_classic(base_size = 12)
)
print(p_6f)
pdf(file.path(out_dir, "Fig6f_RFS_EnR_vs_SF_MammaPrint_low.pdf"),
    width = 7, height = 7)
print(p_6f)
dev.off()

# ---- Figure 6g: EnR vs SF stromal pseudobulk --------------
stroma_pb <- readRDS(file.path(data_dir, "100_percent_stroma_pb.RDS"))
meta_ES <- ductal_meta %>%
  mutate(sample = paste0("ST", orig.ident)) %>%
  filter(ductal_subtype %in% c("EnR", "SF")) %>%
  dplyr::select(sample, ductal_subtype)

# Hallmark gene sets and stroma matrix: same GSVA/limma approach as original.
genesets <- GSEABase::getGmt(
  file.path(data_dir, "h.all.v2023.2.Hs.symbols.gmt")
)
stroma_mat <- as.matrix(stroma_pb)
colnames(stroma_mat) <- paste0("ST", colnames(stroma_mat))
stroma_mat <- stroma_mat[, colSums(is.na(stroma_mat)) < nrow(stroma_mat),
                         drop = FALSE]
stroma_samples <- intersect(colnames(stroma_mat), meta_ES$sample)
stroma_mat <- stroma_mat[, stroma_samples, drop = FALSE]
meta_stroma <- meta_ES %>%
  filter(sample %in% stroma_samples) %>%
  arrange(match(sample, stroma_samples))
stopifnot(identical(meta_stroma$sample, colnames(stroma_mat)))

params_stroma <- GSVA::gsvaParam(
  stroma_mat, geneSets = genesets, kcdf = "Gaussian"
)
gsva_res_stroma <- GSVA::gsva(params_stroma)
module_sig_stroma_m <- t(as.matrix(gsva_res_stroma))
colnames(module_sig_stroma_m) <- sub("^HALLMARK_", "",
                                     colnames(module_sig_stroma_m))

# Explicitly set EnR as reference so SF coefficient is SF - EnR.
meta_stroma$ductal_subtype <- factor(as.character(meta_stroma$ductal_subtype),
                                      levels = c("EnR", "SF"))
design_stroma <- model.matrix(~ ductal_subtype, data = meta_stroma)
fit_stroma <- limma::eBayes(limma::lmFit(t(module_sig_stroma_m),
                                         design_stroma))
stats_stroma <- limma::topTable(
  fit_stroma, coef = "ductal_subtypeSF", number = Inf,
  adjust.method = "fdr"
) %>% tibble::rownames_to_column("Signature") %>% arrange(adj.P.Val)

stromal_sigs <- stats_stroma %>%
  filter(adj.P.Val < 0.05) %>% arrange(adj.P.Val) %>%
  slice_head(n = 10) %>% pull(Signature)
stromal_sigs <- setdiff(stromal_sigs, "UV_RESPONSE_DN")
if (!length(stromal_sigs)) {
  warning("Fig 6g: no significant stromal signatures to plot")
} else {
  heat_stroma <- module_sig_stroma_m[, stromal_sigs, drop = FALSE]
  heat_stroma <- scale(heat_stroma)

  pretty_names <- c(
    ANGIOGENESIS = "Angiogenesis",
    EPITHELIAL_MESENCHYMAL_TRANSITION = "Epithelial–Mesenchymal Transition",
    ESTROGEN_RESPONSE_LATE = "Estrogen Response (Late)",
    ESTROGEN_RESPONSE_EARLY = "Estrogen Response (Early)",
    TGF_BETA_SIGNALING = "TGF-B Signaling",
    HEDGEHOG_SIGNALING = "Hedgehog Signaling",
    APICAL_JUNCTION = "Apical Junction", COAGULATION = "Coagulation",
    KRAS_SIGNALING_UP = "KRAS Signaling (Up)",
    KRAS_SIGNALING_DN = "KRAS Signaling (Down)",
    WNT_BETA_CATENIN_SIGNALING = "WNT/β-Catenin Signaling",
    E2F_TARGETS = "E2F Targets", MYOGENESIS = "Myogenesis",
    MYC_TARGETS_V1 = "MYC Targets (V1)",
    MYC_TARGETS_V2 = "MYC Targets (V2)",
    OXIDATIVE_PHOSPHORYLATION = "Oxidative Phosphorylation",
    NOTCH_SIGNALING = "Notch Signaling",
    IL2_STAT5_SIGNALING = "IL2–STAT5 Signaling", HYPOXIA = "Hypoxia"
  )
  new_names <- pretty_names[colnames(heat_stroma)]
  new_names[is.na(new_names)] <- colnames(heat_stroma)[is.na(new_names)]
  colnames(heat_stroma) <- new_names

  annotation_stroma <- data.frame(
    `Spatial4HR+ subtype` = meta_stroma$ductal_subtype,
    row.names = meta_stroma$sample, check.names = FALSE
  )
  ann_colors <- list(`Spatial4HR+ subtype` =
                       subtype_colors[c("EnR", "SF")])
  draw_stroma <- function() pheatmap::pheatmap(
    heat_stroma, cluster_rows = TRUE, cluster_cols = ncol(heat_stroma) > 1,
    annotation_row = annotation_stroma,
    annotation_names_row = FALSE, annotation_colors = ann_colors,
    color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
    main = "Stroma pseudobulk: EnR vs SF",
    fontsize_row = 8, fontsize_col = 10, angle_col = "45",
    border_color = NA, legend = FALSE
  )
  draw_stroma()
  pdf(file.path(out_dir, "Fig6g_Stroma_EnR_vs_SF_heatmap.pdf"),
      width = 8, height = 8)
  draw_stroma()
  dev.off()
}


############################################################
## Supplementary Fig. 10a - Median-defined GGI groups
############################################################

score_ggi <- ggi_calc$score

ggi_df <- data.frame(
  name = names(score_ggi),
  GGI = as.numeric(score_ggi)
)

ggi_median <- median(ggi_df$GGI, na.rm = TRUE)

ggi_df <- ggi_df %>%
  mutate(
    GGI_group = ifelse(
      GGI <= ggi_median,
      "Low",
      "High"
    )
  )

# Check cutoff and group sizes
ggi_median
table(ggi_df$GGI_group)

library(dplyr)
library(survival)
library(survminer)

ggi_low_surv <- ductal_meta %>%
  inner_join(ggi_df, by = "name") %>%
  filter(
    GGI_group == "Low",
    ductal_subtype %in% c("EnR", "SF")
  ) %>%
  mutate(
    ductal_subtype = factor(
      ductal_subtype,
      levels = c("EnR", "SF")
    )
  )

# Check sample numbers
table(ggi_low_surv$ductal_subtype)

# Check events
table(
  ggi_low_surv$ductal_subtype,
  ggi_low_surv$status
)

# Kaplan-Meier
fit_ggi_low <- survfit(
  Surv(time / 365.25, status) ~ ductal_subtype,
  data = ggi_low_surv
)

p_ggi_low <- ggsurvplot(
  fit_ggi_low,
  data = ggi_low_surv,
  risk.table = TRUE,
  risk.table.height = 0.3,
  risk.table.y.text = TRUE,
  risk.table.y.text.col = TRUE,
  pval = TRUE,
  conf.int = FALSE,
  xlab = "Time (years)",
  ylab = "Relapse-free survival probability",
  legend.title = "Spatial4HR+ subtype\n(GGI-low, median-defined)",
  legend.labs = c("EnR", "SF"),
  palette = c(
    "EnR" = "#8CBF40",
    "SF"  = "#E46B71"
  ),
  break.time.by = 3,
  ggtheme = theme_classic(base_size = 12)
)

print(p_ggi_low)


############################################################
## Supplementary Fig. 10b - PAM50 Luminal A: EnR vs SF
############################################################

luma_surv <- ductal_meta %>%
  filter(
    pam50 == "LumA",
    ductal_subtype %in% c("EnR", "SF")
  ) %>%
  mutate(
    ductal_subtype = factor(
      ductal_subtype,
      levels = c("EnR", "SF")
    )
  )

table(luma_surv$ductal_subtype)

fit_luma <- survfit(
  Surv(time / 365.25, status) ~ ductal_subtype,
  data = luma_surv
)

p_luma <- ggsurvplot(
  fit_luma,
  data = luma_surv,
  risk.table = TRUE,
  risk.table.height = 0.3,
  risk.table.y.text = TRUE,
  risk.table.y.text.col = TRUE,
  pval = TRUE,
  conf.int = FALSE,
  xlab = "Time (years)",
  ylab = "Relapse-free survival probability",
  legend.title = "Spatial4HR+ subtype\n(PAM50 Luminal A)",
  legend.labs = c("EnR", "SF"),
  palette = c(
    "EnR" = "#8CBF40",
    "SF" = "#E46B71"
  ),
  break.time.by = 3,
  ggtheme = theme_classic(base_size = 12)
)

print(p_luma)
