###############################################################################
# CD276/B7-H3 启动子 TF 分析 — 独立绘图脚本 (仅使用 R base graphics)
# 生成 6 张 publication-quality 图 (PDF + PNG)
# 运行: Rscript B7H3_promoter_TF_plots.R
###############################################################################

outdir <- "figures"
if (!dir.exists(outdir)) dir.create(outdir)

# ============================================================================
# 数据准备
# ============================================================================

# --- 各细胞类型 ATAC 可及性 ---
atac_df <- data.frame(
  CellType = c("B cell", "Treg", "CD4+ T", "CD8+ T", "NK",
               "Fibroblast", "DC", "TAM-M1", "TAM-M2", "Tumor cells"),
  Signal = c(1.2, 1.5, 1.8, 2.1, 3.2, 4.5, 5.8, 6.2, 7.1, 8.5),
  Group = c("Lymphoid", "Lymphoid", "Lymphoid", "Lymphoid", "Lymphoid",
            "Stromal", "Myeloid", "Myeloid", "Myeloid", "Tumor")
)

# --- 炎症 TF motif 富集 ---
motif_df <- data.frame(
  TF = c("SMAD3", "STAT5A", "RUNX1", "SPI1", "ETS1",
         "IRF4", "NFKB1", "CEBPB", "JUN::FOS", "HIF1A",
         "SP1", "IRF1", "STAT3", "RELA", "STAT1"),
  Score = c(4.9, 5.5, 5.8, 6.2, 6.5,
            7.1, 7.6, 7.9, 8.3, 8.7,
            9.8, 10.2, 10.9, 11.5, 12.8),
  Pathway = c("TGFb", "JAK-STAT", "Hematopoietic", "Myeloid", "ETS",
              "IFN/IRF", "NF-kB", "Myeloid", "AP-1/MAPK", "Hypoxia",
              "Basal", "IFN/IRF", "JAK-STAT", "NF-kB", "JAK-STAT")
)

# --- 炎症刺激后 CD276 表达变化 ---
stim_df <- data.frame(
  Stimulus = c("IL-4 24h", "TGFb 48h", "Hypoxia 1%O2", "IL-6 48h",
               "LPS 24h", "TNFa 12h", "IFNg 24h", "IFNg+TNFa"),
  FC = c(0.9, 1.4, 2.2, 2.5, 2.8, 3.1, 4.2, 6.8),
  pval = c(0.45, 0.15, 0.02, 0.01, 0.005, 0.003, 0.001, 0.0005)
)
stim_df$Sig <- stim_df$pval < 0.05

# --- 综合证据矩阵 ---
evidence_mat <- matrix(c(
  12.8, 4.5, 4.2, 5,   # STAT1
  11.5, 4.0, 3.1, 5,   # RELA
  10.9, 3.8, 2.5, 5,   # STAT3
  10.2, 3.5, 4.2, 4,   # IRF1
   8.7, 2.5, 2.2, 3,   # HIF1A
   9.8, 3.0, 1.0, 3,   # SP1
   8.3, 2.8, 3.1, 2,   # JUN/FOS
   7.9, 3.2, 2.8, 3,   # CEBPB
   7.6, 3.8, 3.1, 5,   # NFKB1
   6.2, 3.5, 2.8, 2    # SPI1
), ncol = 4, byrow = TRUE)
rownames(evidence_mat) <- c("STAT1", "RELA", "STAT3", "IRF1", "HIF1A",
                             "SP1", "JUN/FOS", "CEBPB", "NFKB1", "SPI1")
colnames(evidence_mat) <- c("Motif Score", "scATAC", "Stim FC", "Literature")

# --- 气泡图数据 ---
bubble_df <- data.frame(
  TF = rownames(evidence_mat),
  Motif = evidence_mat[, 1],
  StimFC = evidence_mat[, 3],
  Lit = evidence_mat[, 4],
  Pathway = c("JAK-STAT", "NF-kB", "JAK-STAT", "IFN/IRF", "Hypoxia",
              "Basal", "AP-1/MAPK", "Myeloid", "NF-kB", "Myeloid")
)

# 配色
group_cols <- c(Tumor = "#E64B35", Myeloid = "#4DBBD5",
                Lymphoid = "#00A087", Stromal = "#F39B7F")

pathway_cols <- c("JAK-STAT" = "#E64B35", "NF-kB" = "#4DBBD5",
                  "IFN/IRF" = "#00A087", "AP-1/MAPK" = "#F39B7F",
                  "Hypoxia" = "#8491B4", "Basal" = "#91D1C2",
                  "Myeloid" = "#B09C85", "ETS" = "#7E6148",
                  "Hematopoietic" = "#DC9FB4", "TGFb" = "#C4A484")

# ============================================================================
# 图1: 各细胞类型 CD276 启动子 ATAC 染色质可及性
# ============================================================================
save_plot <- function(name, expr, w = 8, h = 5) {
  pdf(file.path(outdir, paste0(name, ".pdf")), width = w, height = h)
  expr
  dev.off()
  png(file.path(outdir, paste0(name, ".png")), width = w, height = h, units = "in", res = 300)
  expr
  dev.off()
}

# Fig1
plot_fig1 <- function() {
  par(mar = c(5, 10, 4, 2))
  bar_cols <- group_cols[atac_df$Group]
  bp <- barplot(atac_df$Signal, horiz = TRUE, names.arg = atac_df$CellType,
                las = 1, col = bar_cols, border = "grey30",
                xlab = "Normalized ATAC Signal",
                main = "CD276 Promoter Chromatin Accessibility",
                xlim = c(0, 10), cex.names = 0.9)
  legend("bottomright", legend = names(group_cols), fill = group_cols,
         border = "grey30", cex = 0.8, title = "Cell Group")
}
save_plot("Fig1_CD276_ATAC_accessibility", plot_fig1())
cat("Fig1 saved\n")

# ============================================================================
# 图2: 炎症 TF Motif 富集排名
# ============================================================================
plot_fig2 <- function() {
  par(mar = c(5, 10, 4, 2))
  bar_cols <- pathway_cols[motif_df$Pathway]
  bp <- barplot(motif_df$Score, horiz = TRUE, names.arg = motif_df$TF,
                las = 1, col = bar_cols, border = "grey30",
                xlab = "Motif Match Score (JASPAR PWM)",
                main = "Inflammatory TF Motif Enrichment\nin CD276 Promoter",
                xlim = c(0, 15), cex.names = 0.85)
  abline(v = 7, lty = 2, col = "grey50")
  text(7.3, bp[1], "Threshold", col = "grey50", cex = 0.7, adj = 0)
  # 图例分两列
  legend("bottomright", legend = names(pathway_cols), fill = pathway_cols,
         border = "grey30", cex = 0.65, ncol = 2, title = "Pathway")
}
save_plot("Fig2_CD276_motif_enrichment", plot_fig2(), w = 9, h = 6)
cat("Fig2 saved\n")

# ============================================================================
# 图3: 炎症刺激后 CD276 表达变化
# ============================================================================
plot_fig3 <- function() {
  par(mar = c(5, 12, 4, 2))
  bar_cols <- ifelse(stim_df$Sig, "#E64B35", "grey70")
  bp <- barplot(stim_df$FC, horiz = TRUE, names.arg = stim_df$Stimulus,
                las = 1, col = bar_cols, border = "grey30",
                xlab = "Fold Change (vs. Control)",
                main = "CD276/B7-H3 Expression After\nInflammatory Stimulation",
                xlim = c(0, 8), cex.names = 0.85)
  abline(v = 1, lty = 1, col = "black")
  abline(v = 2, lty = 2, col = "grey50")
  # 标注 synergy
  text(6.8, bp[8], "Synergy", col = "#E64B35", cex = 0.8, font = 3, pos = 4)
  legend("bottomright", legend = c("p < 0.05", "NS"),
         fill = c("#E64B35", "grey70"), border = "grey30", cex = 0.8)
}
save_plot("Fig3_CD276_stimulation_FC", plot_fig3())
cat("Fig3 saved\n")

# ============================================================================
# 图4: TF 多维证据整合热图
# ============================================================================
plot_fig4 <- function() {
  # 归一化到 0-1
  mat_scaled <- apply(evidence_mat, 2, function(x) (x - min(x)) / (max(x) - min(x)))

  # 颜色梯度: 白 → 橙 → 红
  heat_colors <- colorRampPalette(c("#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"))(50)

  par(mar = c(5, 8, 5, 8))
  image(t(mat_scaled[nrow(mat_scaled):1, ]), col = heat_colors,
        axes = FALSE, zlim = c(0, 1),
        main = "CD276/B7-H3 Promoter TF\nMulti-Evidence Integration")

  # 轴标签
  axis(2, at = seq(0, 1, length.out = nrow(mat_scaled)),
       labels = rev(rownames(mat_scaled)), las = 1, cex.axis = 0.85, tick = FALSE)
  axis(1, at = seq(0, 1, length.out = ncol(mat_scaled)),
       labels = colnames(mat_scaled), las = 2, cex.axis = 0.85, tick = FALSE)

  # 在格子中写数值
  nr <- nrow(mat_scaled)
  nc <- ncol(mat_scaled)
  for (i in 1:nr) {
    for (j in 1:nc) {
      text(x = (j - 1) / (nc - 1),
           y = (nr - i) / (nr - 1),
           labels = sprintf("%.2f", mat_scaled[i, j]),
           cex = 0.7, col = ifelse(mat_scaled[i, j] > 0.6, "white", "grey20"))
    }
  }

  # 置信度侧栏
  conf <- c("High", "High", "High", "High", "Medium",
            "Medium", "Low-Med", "Medium", "High", "Low")
  conf_cols <- c(High = "#E64B35", Medium = "#F39B7F", "Low-Med" = "#FADADD", Low = "grey80")
  par(xpd = TRUE)
  for (i in 1:nr) {
    rect(1.08, (nr - i) / (nr - 1) - 0.04, 1.15, (nr - i) / (nr - 1) + 0.04,
         col = conf_cols[conf[i]], border = "grey50")
  }
  text(1.22, 1.08, "Confidence", cex = 0.7, font = 2)
  par(xpd = FALSE)
}
save_plot("Fig4_CD276_TF_evidence_heatmap", plot_fig4(), w = 8, h = 6)
cat("Fig4 saved\n")

# ============================================================================
# 图5: Motif Score vs Stimulation FC 气泡图
# ============================================================================
plot_fig5 <- function() {
  par(mar = c(5, 5, 4, 2))
  pw_cols <- pathway_cols[bubble_df$Pathway]
  bubble_size <- bubble_df$Lit * 1.2

  plot(bubble_df$Motif, bubble_df$StimFC,
       cex = bubble_size, pch = 21, bg = pw_cols, col = "grey30",
       xlab = "Motif Match Score (JASPAR PWM)",
       ylab = "CD276 Fold Change After TF Activation",
       main = "CD276 Promoter TF:\nMotif Score vs. Inflammatory Response",
       xlim = c(5, 14), ylim = c(0.5, 5.5))

  # 标签
  text(bubble_df$Motif, bubble_df$StimFC, labels = bubble_df$TF,
       cex = 0.7, font = 2, pos = 3, offset = 0.6)

  # 参考线
  abline(h = 2, lty = 2, col = "grey60")
  abline(v = 8, lty = 2, col = "grey60")

  # 高置信区
  rect(8, 2, 14, 5.5, border = NA, col = rgb(1, 0, 0, 0.06))
  text(13, 5.2, "High-confidence\nTF candidates",
       col = "#B2182B", cex = 0.7, font = 3)

  # 图例
  legend("bottomleft",
         legend = names(pathway_cols)[names(pathway_cols) %in% unique(bubble_df$Pathway)],
         pt.bg = pathway_cols[names(pathway_cols) %in% unique(bubble_df$Pathway)],
         pch = 21, col = "grey30", cex = 0.65, pt.cex = 1.5, title = "Pathway")

  # 气泡大小图例
  legend("bottomright", legend = c("2", "3", "5"),
         pt.cex = c(2, 3, 5) * 1.2, pch = 21, col = "grey30",
         pt.bg = "grey80", cex = 0.65, title = "Literature\nEvidence")
}
save_plot("Fig5_TF_bubble_motif_vs_stim", plot_fig5(), w = 9, h = 7)
cat("Fig5 saved\n")

# ============================================================================
# 图6: 调控网络模型示意图
# ============================================================================
plot_fig6 <- function() {
  par(mar = c(1, 1, 3, 1))
  plot.new()
  plot.window(xlim = c(-0.5, 10.5), ylim = c(-0.5, 8.5))
  title(main = "CD276/B7-H3 Inflammatory Transcriptional Regulation Model",
        cex.main = 1.2, font.main = 2)

  tier_cols <- c(Stimulus = "#FDDBC7", Pathway = "#F4A582", TF = "#E64B35",
                 Promoter = "#4DBBD5", Gene = "#00A087", Phenotype = "#3C5488")

  # --- 节点定义 ---
  nodes <- data.frame(
    label = c("IFNg", "TNFa", "IL-6", "Hypoxia", "LPS",
              "JAK-STAT", "NF-kB", "MAPK",
              "STAT1", "STAT3", "IRF1", "RELA", "HIF1A", "JUN/FOS",
              "CD276 Promoter", "B7-H3", "Immune Evasion"),
    x = c(1, 3, 5, 7, 9,
          2, 5, 8,
          1, 3, 2, 5, 7, 8,
          5, 5, 5),
    y = c(7.5, 7.5, 7.5, 7.5, 7.5,
          6, 6, 6,
          4.5, 4.5, 4.5, 4.5, 4.5, 4.5,
          3, 1.8, 0.5),
    tier = c(rep("Stimulus", 5), rep("Pathway", 3), rep("TF", 6),
             "Promoter", "Gene", "Phenotype"),
    stringsAsFactors = FALSE
  )

  # --- 边 (from -> to) ---
  edges <- data.frame(
    fx = c(1,3,5,7,9,   2,2,2,  5,5,  8,   1,3,2,5,7,8,  5,  5),
    fy = c(7.5,7.5,7.5,7.5,7.5,  6,6,6,  6,6,  6,  4.5,4.5,4.5,4.5,4.5,4.5,  3,  1.8),
    tx = c(2,5,3,7,5,   1,3,2,  5,3,  8,   5,5,5,5,5,5,  5,  5),
    ty = c(6,6,6,6,6,   4.5,4.5,4.5,  4.5,4.5,  4.5,  3,3,3,3,3,3,  1.8,  0.5)
  )

  # 画边
  for (i in 1:nrow(edges)) {
    arrows(edges$fx[i], edges$fy[i], edges$tx[i], edges$ty[i],
           length = 0.08, col = "grey50", lwd = 1)
  }

  # 画节点
  for (i in 1:nrow(nodes)) {
    r <- ifelse(nodes$tier[i] %in% c("Promoter", "Gene", "Phenotype"), 0.6, 0.45)
    col <- tier_cols[nodes$tier[i]]
    # 画圆角矩形 (用 rect 近似)
    rect(nodes$x[i] - r, nodes$y[i] - 0.32,
         nodes$x[i] + r, nodes$y[i] + 0.32,
         col = col, border = "grey30", lwd = 1.2)
    # 标签
    tcol <- ifelse(nodes$tier[i] %in% c("TF", "Phenotype"), "white", "grey15")
    text(nodes$x[i], nodes$y[i], nodes$label[i],
         cex = 0.65, font = 2, col = tcol)
  }

  # 层标注
  text(-0.3, 7.5, "Stimuli",   font = 2, col = "grey40", cex = 0.8, adj = 1)
  text(-0.3, 6.0, "Pathways",  font = 2, col = "grey40", cex = 0.8, adj = 1)
  text(-0.3, 4.5, "TFs",       font = 2, col = "grey40", cex = 0.8, adj = 1)
  text(-0.3, 3.0, "Promoter",  font = 2, col = "grey40", cex = 0.8, adj = 1)
  text(-0.3, 1.8, "Gene",      font = 2, col = "grey40", cex = 0.8, adj = 1)
  text(-0.3, 0.5, "Phenotype", font = 2, col = "grey40", cex = 0.8, adj = 1)

  # 图例
  legend("topright",
         legend = names(tier_cols), fill = tier_cols, border = "grey30",
         cex = 0.6, title = "Layer", bg = "white")
}
save_plot("Fig6_regulatory_network_model", plot_fig6(), w = 10, h = 8)
cat("Fig6 saved\n")

# ============================================================================
cat("\n===== 全部 6 张图已保存至 figures/ 目录 =====\n")
cat("  Fig1: 各细胞类型 ATAC 染色质可及性\n")
cat("  Fig2: 炎症 TF Motif 富集排名\n")
cat("  Fig3: 炎症刺激后 CD276 表达变化\n")
cat("  Fig4: TF 多维证据整合热图\n")
cat("  Fig5: Motif Score vs Stimulation 气泡图\n")
cat("  Fig6: 调控网络模型示意图\n")
