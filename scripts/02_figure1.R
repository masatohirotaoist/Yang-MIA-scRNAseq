library(Seurat)
library(ggplot2)
library(dplyr)
library(RColorBrewer)

obj <- readRDS("obj.rds")

DefaultAssay(obj) <- "RNA"
Idents(obj) <- "seurat_clusters"

cluster_cols <- c(
  brewer.pal(9, "Set1"),
  brewer.pal(8, "Set2"),
  brewer.pal(9, "Set3")
)

condition_cols <- c("Ctrl" = "#579FF5", "MIA" = "#D72450")

# Figure 1A
p1 <- DimPlot(
  obj, reduction = "tsne",
  cols = cluster_cols, label = TRUE, pt.size = 0.3
) + NoLegend()

ggsave("Fig1A_clusters.pdf", p1, width = 6, height = 5)

ann <- read.csv("../metadata/figure1_cell_types.csv")

obj$cell_type <- ann$cell_type[
  match(as.character(obj$seurat_clusters), ann$cluster)
]

p2 <- DimPlot(
  obj, reduction = "tsne",
  group.by = "cell_type", pt.size = 0.3
)

ggsave("Fig1A_cell_types.pdf", p2, width = 8, height = 5)

# Figure 1B
genes <- c("Hes5", "Meis2", "Sox14", "Pax2", "Pax6", "Rora")

p3 <- FeaturePlot(
  obj, features = genes,
  reduction = "tsne",
  cols = c("grey90", "#CB181D"),
  pt.size = 0.3,
  keep.scale = "all",
  ncol = 3
)

ggsave("Fig1B_markers.pdf", p3, width = 9, height = 6)

# Figure 1C
p4 <- DimPlot(
  obj, reduction = "tsne",
  group.by = "LibraryID",
  split.by = "LibraryID",
  cols = condition_cols,
  pt.size = 0.3
) + NoLegend()

ggsave("Fig1C_conditions.pdf", p4, width = 8, height = 4)

# Figure 1D
df <- obj@meta.data %>%
  count(seurat_clusters, LibraryID) %>%
  group_by(LibraryID) %>%
  mutate(frequency = n / sum(n)) %>%
  group_by(seurat_clusters) %>%
  mutate(percentage = frequency / sum(frequency) * 100) %>%
  ungroup()

p5 <- ggplot(df, aes(seurat_clusters, percentage, fill = LibraryID)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = condition_cols, breaks = c("MIA", "Ctrl")) +
  scale_y_continuous(breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = "Cluster ID", y = "Percentage", fill = NULL) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    legend.position = "top"
  )

ggsave("Fig1D.pdf", p5, width = 7, height = 3.5)

# Cluster markers
markers <- FindAllMarkers(obj)

write.csv(markers, "Fig1_all_markers.csv", row.names = FALSE)
