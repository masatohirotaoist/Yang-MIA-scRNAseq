library(Seurat)

# Load data
ctrl <- Read10X("data/Ctrl/filtered_feature_bc_matrix/")
mia <- Read10X("data/MIA/filtered_feature_bc_matrix/")

colnames(ctrl) <- paste0("Ctrl_", colnames(ctrl))
colnames(mia) <- paste0("MIA_", colnames(mia))

stopifnot(identical(rownames(ctrl), rownames(mia)))

obj <- CreateSeuratObject(
  counts = cbind(ctrl, mia),
  min.cells = 3,
  min.features = 200
)

obj$LibraryID <- sub("_.*", "", colnames(obj))

# Quality control
obj$percent.mt <- PercentageFeatureSet(obj, pattern = "^mt-")

obj <- subset(
  obj,
  subset = nFeature_RNA > 200 &
    nFeature_RNA < 4000 &
    percent.mt < 5
)

# Normalization and scaling
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)

obj <- ScaleData(
  obj,
  features = rownames(obj),
  vars.to.regress = c("nCount_RNA", "percent.mt")
)

# Dimensionality reduction and clustering
obj <- RunPCA(obj, npcs = 30)
obj <- RunTSNE(obj, dims = 1:20, check_duplicates = FALSE, seed.use = 3)
obj <- FindNeighbors(obj, dims = 1:20)
obj <- FindClusters(obj, resolution = 1.5)

saveRDS(obj, "obj.rds")