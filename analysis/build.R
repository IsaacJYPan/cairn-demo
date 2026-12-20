library(Seurat)
library(jsonlite)
set.seed(42)
url <- paste0("https://cf.10xgenomics.com/samples/cell-exp/1.1.0/",
              "pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz")
archive <- tempfile()
download.file(url, archive, mode = "wb")
stopifnot(digest::digest(file = archive, algo = "sha256") ==
  "847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5")
untar(archive, exdir = tempdir())
counts <- Read10X(file.path(tempdir(), "filtered_gene_bc_matrices/hg19"))
obj <- CreateSeuratObject(counts, min.cells = 3, min.features = 200)
stopifnot(ncol(obj) == 2700)
obj$mt <- PercentageFeatureSet(obj, pattern = "^MT-")
qc <- data.frame(genes = obj$nFeature_RNA, umi = obj$nCount_RNA, mt = obj$mt)
keep <- with(qc, genes > 200 & genes < 2500 & mt < 5)
obj <- subset(obj, cells = colnames(obj)[keep])
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, nfeatures = 2000)
obj <- ScaleData(obj)
obj <- RunPCA(obj, npcs = 30, seed.use = 42)
obj <- FindNeighbors(obj, dims = 1:10)
obj <- RunUMAP(obj, dims = 1:10, seed.use = 42)
genes <- c("CD3D","IL7R","CCR7","CD8A","LYZ","CD14","FCGR3A","MS4A1",
           "CD79A","NKG7","GNLY","FCER1A","CST3","PPBP","PF4")
runs <- list()
for (res in c(0.2, 0.5, 1)) {
  obj <- FindClusters(obj, resolution = res, random.seed = 42)
  markers <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25,
                            logfc.threshold = 0.25, return.thresh = 1)
  significant <- subset(markers, p_val_adj < 0.05)
  ranked <- lapply(levels(obj), function(id) {
    m <- subset(significant, cluster == id)
    head(m[order(-m$avg_log2FC), c("gene","avg_log2FC","pct.1","pct.2","p_val_adj")], 8)
  })
  genes <- union(genes, unlist(lapply(ranked, function(m) m$gene)))
  runs[[as.character(res)]] <- list(ids = as.integer(as.character(Idents(obj))), markers = ranked)
}
expression <- LayerData(obj, layer = "data")[genes, , drop = FALSE]
result <- list(qc = qc, keep = keep, umap = unname(Embeddings(obj, "umap")),
               runs = runs, expression = setNames(lapply(genes, function(g)
                 round(as.numeric(expression[g, ]), 4)), genes))
write_json(result, "public/pbmc.json", digits = NA)
writeLines(capture.output(sessionInfo()), "analysis/session.txt")
