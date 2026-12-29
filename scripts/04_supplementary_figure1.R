library(Seurat)
library(ggplot2)

obj <- readRDS("obj.rds")

DefaultAssay(obj) <- "RNA"
Idents(obj) <- "seurat_clusters"

condition_cols <- c("Ctrl" = "#579FF5", "MIA" = "#D72450")

# Supplementary Figure 1A
p1 <- FeaturePlot(
  obj,
  features = c("Isl1", "Rgs5", "Cldn5"),
  reduction = "tsne",
  cols = c("grey90", "#CB181D"),
  pt.size = 0.3,
  keep.scale = "all",
  ncol = 2
)

ggsave("SuppFig1A_markers.pdf", p1, width = 6, height = 6)

# Supplementary Figure 1B
obj$xist_percent <- PercentageFeatureSet(obj, features = "Xist")

obj$Xist_status <- ifelse(obj$xist_percent > 0, "Xist+", "Xist-")

obj$Xist_group <- factor(
  paste(obj$Xist_status, obj$LibraryID),
  levels = c("Xist+ MIA", "Xist+ Ctrl", "Xist- MIA", "Xist- Ctrl")
)

p2 <- DimPlot(
  obj,
  reduction = "tsne",
  group.by = "LibraryID",
  split.by = "Xist_group",
  cols = condition_cols,
  pt.size = 0.3,
  ncol = 2
) + NoLegend()

ggsave("SuppFig1B_Xist.pdf", p2, width = 8, height = 7)