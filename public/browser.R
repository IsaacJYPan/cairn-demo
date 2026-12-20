suppressPackageStartupMessages(library(Seurat))
options(mc.cores = 1)
future::plan("sequential")
input <- readRDS("/tmp/pbmc.gz")
runStep <- function() {
  set.seed(42)
  params <- jsonlite::read_json("/tmp/settings.json", simplifyVector=TRUE)
  p <- params$p
  stage <- params$stage
  if (stage == "qc") {
    take <- with(input[[]], nFeature_RNA > p$minGenes & nFeature_RNA < p$maxGenes &
                           mt < p$mt & nCount_RNA > p$counts)
    stopifnot(sum(take) >= 60)
    filtered <<- subset(input, cells=colnames(input)[take])
    processed <<- NULL
    result <- list(cells=ncol(filtered))
  } else if (stage == "pca") {
    x <- NormalizeData(filtered, scale.factor=p$scale, verbose=FALSE)
    x <- FindVariableFeatures(x, nfeatures=p$variable, verbose=FALSE)
    x <- ScaleData(x, verbose=FALSE)
    processed <<- RunPCA(x, npcs=p$pcs, seed.use=42, verbose=FALSE)
    result <- list(cells=ncol(x), sd=Stdev(processed,"pca"))
    result$loadings <- apply(Loadings(processed,"pca")[,1:5],2,function(z) {
      genes <- names(sort(z))
      paste(c(rev(tail(genes,4)),head(genes,4)),collapse=", ")
    })
  } else {
    stopifnot(stage == "cluster")
    dims <- seq_len(p$dims)
    x <- FindNeighbors(processed, dims=dims, verbose=FALSE)
    x <- FindClusters(x, resolution=p$resolution, random.seed=42, verbose=FALSE)
    x <- RunUMAP(x, dims=dims, n.neighbors=p$neighbors, min.dist=p$distance,
                 seed.use=42, verbose=FALSE)
    result <- list(cells=ncol(x), xy=unname(Embeddings(x,"umap")),
                   ids=as.integer(as.character(Idents(x))))
    genes <- c("CD3D","MS4A1","LYZ","NKG7","PPBP","CD79A","CD8A","IL7R","FCGR3A","GNLY")
    expr <- LayerData(x, layer="data")[genes,,drop=FALSE]
    result$expression <- setNames(lapply(genes,function(g) as.numeric(expr[g,])),genes)
  }
  as.character(jsonlite::toJSON(result,digits=5,auto_unbox=TRUE))
}
