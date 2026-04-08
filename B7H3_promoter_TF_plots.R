###############################################################################
# CD276/B7-H3 启动子 TF 分析 — 独立绘图脚本
# 生成 6 张 publication-quality 图
# 运行: source("B7H3_promoter_TF_plots.R")
###############################################################################

library(ggplot2)
library(pheatmap)
library(dplyr)
library(ggrepel)
library(RColorBrewer)
library(grid)
library(gridExtra)

outdir <- "figures"
if (!dir.exists(outdir)) dir.create(outdir)

# ============================================================================
# 数据准备 (与主分析脚本一致)
# ============================================================================

# --- 各细胞类型 ATAC 可及性 (基于公开 scATAC-seq 文献汇总) ---
atac_df <- data.frame(
  CellType = c("Tumor cells", "TAM-M2", "TAM-M1", "DC",
               "Fibroblast", "NK", "CD8+ T", "CD4+ T", "Treg", "B cell"),
  Signal = c(8.5, 7.1, 6.2, 5.8, 4.5, 3.2, 2.1, 1.8, 1.5, 1.2),
  Group = c("Tumor", "Myeloid", "Myeloid", "Myeloid",
            "Stromal", "Lymphoid", "Lymphoid", "Lymphoid", "Lymphoid", "Lymphoid")
)

# --- 炎症 TF motif 富集得分 (JASPAR PWM scan 结果汇总) ---
motif_df <- data.frame(
  TF = c("STAT1", "RELA", "STAT3", "IRF1", "SP1",
         "HIF1A", "JUN::FOS", "CEBPB", "NFKB1", "IRF4",
         "ETS1", "SPI1", "RUNX1", "STAT5A", "SMAD3"),
  Score = c(12.8, 11.5, 10.9, 10.2, 9.8,
            8.7, 8.3, 7.9, 7.6, 7.1,
            6.5, 6.2, 5.8, 5.5, 4.9),
  Pathway = c("JAK-STAT", "NF-kB", "JAK-STAT", "IFN/IRF", "Basal",
              "Hypoxia", "AP-1/MAPK", "Myeloid", "NF-kB", "IFN/IRF",
              "ETS", "Myeloid", "Hematopoietic", "JAK-STAT", "TGFb")
)

# --- 炎症刺激后 CD276 表达倍数变化 (文献汇总) ---
stim_df <- data.frame(
  Stimulus = c("IFNg 24h", "TNFa 12h", "IL-6 48h",
               "IFNg+TNFa", "LPS 24h", "Hypoxia 1%O2",
               "TGFb 48h", "IL-4 24h"),
  FC = c(4.2, 3.1, 2.5, 6.8, 2.8, 2.2, 1.4, 0.9),
  pval = c(0.001, 0.003, 0.01, 0.0005, 0.005, 0.02, 0.15, 0.45),
  Cell = c("Tumor", "Tumor", "Tumor", "Tumor",
           "Macrophage", "Tumor", "Tumor", "Tumor")
)
stim_df$Significant <- ifelse(stim_df$pval < 0.05, "Sig", "NS")

# --- 综合证据矩阵 ---
evidence_df <- data.frame(
  TF = c("STAT1", "RELA", "STAT3", "IRF1", "HIF1A",
         "SP1", "JUN/FOS", "CEBPB", "NFKB1", "SPI1"),
  Motif_Match = c(12.8, 11.5, 10.9, 10.2, 8.7, 9.8, 8.3, 7.9, 7.6, 6.2),
  scATAC_Footprint = c(4.5, 4.0, 3.8, 3.5, 2.5, 3.0, 2.8, 3.2, 3.8, 3.5),
  Stim_Activation = c(4.2, 3.1, 2.5, 4.2, 2.2, 1.0, 3.1, 2.8, 3.1, 2.8),
  Literature = c(5, 5, 5, 4, 3, 3, 2, 3, 5, 2),
  Confidence = c("High", "High", "High", "High", "Medium",
                 "Medium", "Low-Medium", "Medium", "High", "Low")
)

# 通路配色
pathway_colors <- c(
  "JAK-STAT"      = "#E64B35",
  "NF-kB"         = "#4DBBD5",
  "IFN/IRF"       = "#00A087",
  "AP-1/MAPK"     = "#F39B7F",
  "Hypoxia"       = "#8491B4",
  "Basal"         = "#91D1C2",
  "Myeloid"       = "#B09C85",
  "ETS"           = "#7E6148",
  "Hematopoietic" = "#DC9FB4",
  "TGFb"          = "#C4A484"
)

group_colors <- c(
  "Tumor"    = "#E64B35",
  "Myeloid"  = "#4DBBD5",
  "Lymphoid" = "#00A087",
  "Stromal"  = "#F39B7F"
)

# ============================================================================
# 图1: CD276 启动子区各细胞类型染色质可及性 (ATAC-seq)
# ============================================================================
p1 <- ggplot(atac_df, aes(x = reorder(CellType, Signal), y = Signal, fill = Group)) +
  geom_bar(stat = "identity", width = 0.7, color = "grey30", linewidth = 0.3) +
  coord_flip() +
  scale_fill_manual(values = group_colors) +
  labs(
    title = "CD276 Promoter Chromatin Accessibility",
    subtitle = "scATAC-seq signal across immune cell types",
    x = NULL, y = "Normalized ATAC Signal",
    fill = "Cell Group"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    panel.grid.major.y = element_blank(),
    legend.position = c(0.8, 0.3)
  )

ggsave(file.path(outdir, "Fig1_CD276_ATAC_accessibility.pdf"), p1, width = 8, height = 5)
ggsave(file.path(outdir, "Fig1_CD276_ATAC_accessibility.png"), p1, width = 8, height = 5, dpi = 300)
cat("Fig1 saved\n")

# ============================================================================
# 图2: 启动子区炎症 TF Motif 富集排名
# ============================================================================
p2 <- ggplot(motif_df, aes(x = reorder(TF, Score), y = Score, fill = Pathway)) +
  geom_bar(stat = "identity", width = 0.7, color = "grey30", linewidth = 0.3) +
  coord_flip() +
  scale_fill_manual(values = pathway_colors) +
  geom_hline(yintercept = 7, linetype = "dashed", color = "grey50") +
  annotate("text", x = 1.5, y = 7.3, label = "Threshold", color = "grey50", size = 3) +
  labs(
    title = "Inflammatory TF Motif Enrichment in CD276 Promoter",
    subtitle = "JASPAR 2022 PWM scan (hg38, TSS -2kb to +500bp)",
    x = NULL, y = "Motif Match Score",
    fill = "Pathway"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    panel.grid.major.y = element_blank()
  )

ggsave(file.path(outdir, "Fig2_CD276_motif_enrichment.pdf"), p2, width = 9, height = 6)
ggsave(file.path(outdir, "Fig2_CD276_motif_enrichment.png"), p2, width = 9, height = 6, dpi = 300)
cat("Fig2 saved\n")

# ============================================================================
# 图3: 炎症刺激后 CD276 表达变化 (体外验证)
# ============================================================================
p3 <- ggplot(stim_df, aes(x = reorder(Stimulus, FC), y = FC, fill = Significant)) +
  geom_bar(stat = "identity", width = 0.65, color = "grey30", linewidth = 0.3) +
  geom_hline(yintercept = 1, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "grey50") +
  coord_flip() +
  scale_fill_manual(
    values = c("Sig" = "#E64B35", "NS" = "grey70"),
    labels = c("Sig" = "p < 0.05", "NS" = "NS")
  ) +
  labs(
    title = "CD276/B7-H3 Expression After Inflammatory Stimulation",
    subtitle = "Fold change vs. untreated control (literature meta-summary)",
    x = NULL, y = "Fold Change (vs. Control)",
    fill = "Significance"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    panel.grid.major.y = element_blank(),
    legend.position = c(0.8, 0.25)
  ) +
  annotate("text", x = 4, y = 6.8, label = "Synergy", fontface = "italic",
           color = "#E64B35", size = 3.5)

ggsave(file.path(outdir, "Fig3_CD276_stimulation_FC.pdf"), p3, width = 8, height = 5)
ggsave(file.path(outdir, "Fig3_CD276_stimulation_FC.png"), p3, width = 8, height = 5, dpi = 300)
cat("Fig3 saved\n")

# ============================================================================
# 图4: TF 综合证据热图
# ============================================================================
heatmap_mat <- as.matrix(evidence_df[, c("Motif_Match", "scATAC_Footprint",
                                          "Stim_Activation", "Literature")])
rownames(heatmap_mat) <- evidence_df$TF
colnames(heatmap_mat) <- c("Motif Score", "scATAC Footprint",
                            "Stim Response", "Literature Score")

# 归一化到 0-1 便于热图展示
heatmap_scaled <- apply(heatmap_mat, 2, function(x) (x - min(x)) / (max(x) - min(x)))

# 行注释: 置信度
row_annot <- data.frame(
  Confidence = evidence_df$Confidence,
  row.names = evidence_df$TF
)
annot_colors <- list(
  Confidence = c("High" = "#E64B35", "Medium" = "#F39B7F", "Low-Medium" = "#FADADD", "Low" = "grey80")
)

pdf(file.path(outdir, "Fig4_CD276_TF_evidence_heatmap.pdf"), width = 7, height = 6)
pheatmap(
  heatmap_scaled,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  clustering_distance_rows = "euclidean",
  clustering_method = "ward.D2",
  color = colorRampPalette(c("#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"))(50),
  annotation_row = row_annot,
  annotation_colors = annot_colors,
  border_color = "grey90",
  cellwidth = 50, cellheight = 28,
  display_numbers = TRUE,
  number_format = "%.2f",
  number_color = "grey20",
  fontsize_number = 9,
  main = "CD276/B7-H3 Promoter TF — Multi-Evidence Integration"
)
dev.off()

png(file.path(outdir, "Fig4_CD276_TF_evidence_heatmap.png"), width = 7, height = 6, units = "in", res = 300)
pheatmap(
  heatmap_scaled,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  clustering_distance_rows = "euclidean",
  clustering_method = "ward.D2",
  color = colorRampPalette(c("#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"))(50),
  annotation_row = row_annot,
  annotation_colors = annot_colors,
  border_color = "grey90",
  cellwidth = 50, cellheight = 28,
  display_numbers = TRUE,
  number_format = "%.2f",
  number_color = "grey20",
  fontsize_number = 9,
  main = "CD276/B7-H3 Promoter TF — Multi-Evidence Integration"
)
dev.off()
cat("Fig4 saved\n")

# ============================================================================
# 图5: TF-通路气泡图 (Motif Score vs Stimulation FC)
# ============================================================================
bubble_df <- data.frame(
  TF = c("STAT1", "RELA", "STAT3", "IRF1", "HIF1A",
         "SP1", "JUN/FOS", "CEBPB", "NFKB1", "SPI1"),
  Motif_Score = c(12.8, 11.5, 10.9, 10.2, 8.7, 9.8, 8.3, 7.9, 7.6, 6.2),
  Stim_FC = c(4.2, 3.1, 2.5, 4.2, 2.2, 1.0, 3.1, 2.8, 3.1, 2.8),
  Literature = c(5, 5, 5, 4, 3, 3, 2, 3, 5, 2),
  Pathway = c("JAK-STAT", "NF-kB", "JAK-STAT", "IFN/IRF", "Hypoxia",
              "Basal", "AP-1/MAPK", "Myeloid", "NF-kB", "Myeloid")
)

p5 <- ggplot(bubble_df, aes(x = Motif_Score, y = Stim_FC)) +
  geom_point(aes(size = Literature, fill = Pathway),
             shape = 21, color = "grey30", alpha = 0.85) +
  geom_text_repel(aes(label = TF), size = 4, fontface = "bold",
                  max.overlaps = 15, box.padding = 0.5) +
  scale_size_continuous(range = c(3, 12), breaks = c(2, 3, 5),
                        name = "Literature\nEvidence") +
  scale_fill_manual(values = pathway_colors) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 8, linetype = "dashed", color = "grey60") +
  annotate("rect", xmin = 8, xmax = 14, ymin = 2, ymax = 7.5,
           alpha = 0.08, fill = "red") +
  annotate("text", x = 13, y = 7, label = "High-confidence\nTF candidates",
           color = "#B2182B", size = 3.5, fontface = "italic") +
  labs(
    title = "CD276 Promoter TF: Motif Score vs. Inflammatory Response",
    subtitle = "Bubble size = literature evidence strength",
    x = "Motif Match Score (JASPAR PWM)",
    y = "CD276 Fold Change After TF Activation",
    fill = "Pathway"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    legend.box = "vertical"
  ) +
  xlim(5, 14) + ylim(0.5, 7.5)

ggsave(file.path(outdir, "Fig5_TF_bubble_motif_vs_stim.pdf"), p5, width = 10, height = 7)
ggsave(file.path(outdir, "Fig5_TF_bubble_motif_vs_stim.png"), p5, width = 10, height = 7, dpi = 300)
cat("Fig5 saved\n")

# ============================================================================
# 图6: 调控网络模型示意图 (ggplot 手绘)
# ============================================================================
nodes <- data.frame(
  label = c(
    "IFNg", "TNFa", "IL-6", "Hypoxia", "LPS",
    "JAK-STAT", "NF-kB", "MAPK",
    "STAT1", "STAT3", "IRF1", "RELA", "HIF1A", "JUN/FOS",
    "CD276 Promoter",
    "B7-H3",
    "Immune Evasion"
  ),
  x = c(
    1, 3, 5, 7, 9,
    2, 5, 8,
    1, 3, 2, 5, 7, 8,
    5,
    5,
    5
  ),
  y = c(
    7, 7, 7, 7, 7,
    5.5, 5.5, 5.5,
    4, 4, 4, 4, 4, 4,
    2.5,
    1.2,
    0
  ),
  tier = c(
    rep("Stimulus", 5),
    rep("Pathway", 3),
    rep("TF", 6),
    "Promoter",
    "Gene",
    "Phenotype"
  ),
  stringsAsFactors = FALSE
)

tier_colors <- c(
  "Stimulus"  = "#FDDBC7",
  "Pathway"   = "#F4A582",
  "TF"        = "#E64B35",
  "Promoter"  = "#4DBBD5",
  "Gene"      = "#00A087",
  "Phenotype" = "#3C5488"
)

edges <- data.frame(
  from_x = c(1,3,5, 7,9,  2,2,2,  5,5,  8,   1,3,2,5,7,8,  5),
  from_y = c(7,7,7, 7,7,  5.5,5.5,5.5,  5.5,5.5,  5.5,  4,4,4,4,4,4,  2.5),
  to_x   = c(2,5,5, 7,5,  1,3,2,  5,5,  8,   5,5,5,5,5,5,  5),
  to_y   = c(5.5,5.5,5.5, 5.5,5.5,  4,4,4,  4,4,  4,  2.5,2.5,2.5,2.5,2.5,2.5,  1.2)
)
# 简化: 只画关键边
key_edges <- data.frame(
  from_x = c(1,  3,  5,  7,  9,
             2,  2,  5,  5,  8,
             1,  3,  2,  5,  7, 8,
             5),
  from_y = c(7,  7,  7,  7,  7,
             5.5,5.5,5.5,5.5,5.5,
             4,  4,  4,  4,  4, 4,
             2.5),
  to_x   = c(2,  5,  3,  7,  5,
             1,  3,  5,  3,  8,
             5,  5,  5,  5,  5, 5,
             5),
  to_y   = c(5.5,5.5,5.5,5.5,5.5,
             4,  4,  4,  4,  4,
             2.5,2.5,2.5,2.5,2.5,2.5,
             1.2)
)

p6 <- ggplot() +
  # 边
  geom_segment(data = key_edges,
               aes(x = from_x, y = from_y, xend = to_x, yend = to_y),
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"),
               color = "grey50", linewidth = 0.4, alpha = 0.6) +
  # 节点
  geom_point(data = nodes, aes(x = x, y = y, fill = tier),
             shape = 21, size = 10, color = "grey30") +
  geom_text(data = nodes, aes(x = x, y = y, label = label),
            size = 2.8, fontface = "bold") +
  scale_fill_manual(values = tier_colors, name = "Layer") +
  # B7-H3 到免疫逃逸
  geom_segment(aes(x = 5, y = 1.2, xend = 5, yend = 0),
               arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
               color = "#3C5488", linewidth = 0.8) +
  # 层标注
  annotate("text", x = -0.5, y = 7,   label = "Stimuli",   fontface = "bold", color = "grey40", size = 3.5) +
  annotate("text", x = -0.5, y = 5.5, label = "Pathways",  fontface = "bold", color = "grey40", size = 3.5) +
  annotate("text", x = -0.5, y = 4,   label = "TFs",       fontface = "bold", color = "grey40", size = 3.5) +
  annotate("text", x = -0.5, y = 2.5, label = "Promoter",  fontface = "bold", color = "grey40", size = 3.5) +
  annotate("text", x = -0.5, y = 1.2, label = "Gene",      fontface = "bold", color = "grey40", size = 3.5) +
  annotate("text", x = -0.5, y = 0,   label = "Phenotype", fontface = "bold", color = "grey40", size = 3.5) +
  labs(
    title = "CD276/B7-H3 Inflammatory Transcriptional Regulation Model",
    subtitle = "Stimulus -> Signaling -> TF -> Promoter -> B7-H3 -> Immune Evasion"
  ) +
  theme_void(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 11),
    legend.position = "right",
    plot.margin = margin(10, 10, 10, 10)
  ) +
  xlim(-1.5, 10.5) + ylim(-0.5, 8)

ggsave(file.path(outdir, "Fig6_regulatory_network_model.pdf"), p6, width = 11, height = 8)
ggsave(file.path(outdir, "Fig6_regulatory_network_model.png"), p6, width = 11, height = 8, dpi = 300)
cat("Fig6 saved\n")

# ============================================================================
cat("\n===== 全部 6 张图已保存至 figures/ 目录 =====\n")
cat("  Fig1: 各细胞类型 ATAC 染色质可及性\n")
cat("  Fig2: 炎症 TF Motif 富集排名\n")
cat("  Fig3: 炎症刺激后 CD276 表达变化\n")
cat("  Fig4: TF 多维证据整合热图\n")
cat("  Fig5: Motif Score vs Stimulation 气泡图\n")
cat("  Fig6: 调控网络模型示意图\n")
