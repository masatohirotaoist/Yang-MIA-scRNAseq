library(Seurat)
library(ggplot2)
library(dplyr)
library(RColorBrewer)

obj <- readRDS("obj.rds")

DefaultAssay(obj) <- "RNA"
Idents(obj) <- "seurat_clusters"

condition_cols <- c("Ctrl" = "#579FF5", "MIA" = "#D72450")

# CN subclustering
spe <- subset(obj, idents = c(14, 22, 16, 3, 19))

spe$parent_cluster <- spe$seurat_clusters

spe <- NormalizeData(spe)
spe <- FindVariableFeatures(spe, selection.method = "vst", nfeatures = 2000)
spe <- ScaleData(spe, features = rownames(spe))
spe <- RunPCA(spe)
spe <- FindNeighbors(spe, dims = 1:15)
spe <- FindClusters(spe, resolution = 0.5)
spe <- RunTSNE(spe, dims = 1:15)

saveRDS(spe, "Yang_CN.rds")

# Figure 2A
p1 <- DimPlot(
  spe, reduction = "tsne",
  group.by = "LibraryID",
  split.by = "LibraryID",
  cols = condition_cols,
  pt.size = 0.3
) + NoLegend()

ggsave("Fig2A_CN_conditions.pdf", p1, width = 8, height = 4)

# Figure 2B
df <- spe@meta.data %>%
  count(seurat_clusters, LibraryID) %>%
  group_by(LibraryID) %>%
  mutate(frequency = n / sum(n)) %>%
  group_by(seurat_clusters) %>%
  mutate(percentage = frequency / sum(frequency) * 100) %>%
  ungroup()

p2 <- ggplot(df, aes(seurat_clusters, percentage, fill = LibraryID)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = condition_cols, breaks = c("MIA", "Ctrl")) +
  scale_y_continuous(breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = "Cluster ID", y = "Percentage", fill = NULL) +
  theme_classic() +
  theme(legend.position = "top")

ggsave("Fig2B.pdf", p2, width = 7, height = 3.5)

# Figure 2C
for (genes in list(c("Meis2", "Lhx9"), c("Sox14", "Gata3"))) {
  
  p <- FeaturePlot(
    spe, features = genes,
    reduction = "tsne",
    blend = TRUE,
    cols = c("lightgrey", "red", "blue"),
    pt.size = 0.3
  )
  
  ggsave(
    paste0("Fig2C_", paste(genes, collapse = "_"), ".pdf"),
    p, width = 9, height = 3.5
  )
}

# Figure 2D
markers <- FindAllMarkers(spe)

write.csv(markers, "Fig2_all_markers.csv", row.names = FALSE)

genes <- read.csv("../metadata/figure2_heatmap_genes.csv")$gene

p4 <- DoHeatmap(
  spe, features = genes,
  group.by = "seurat_clusters",
  size = 3
) +
  scale_fill_gradientn(colors = rev(brewer.pal(9, "RdYlBu")))

ggsave("Fig2D_heatmap.pdf", p4, width = 8, height = 14)
