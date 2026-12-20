# Cairn · PBMC3k analysis

[**Launch interactive demo**](https://cairn-demo-t74o.onrender.com/) · [Seurat in R](https://cairn-demo-t74o.onrender.com/?compute=browser) · [Reference markers](https://cairn-demo-t74o.onrender.com/reference.html)

Explore 2,700 human peripheral blood mononuclear cells with scran.js or Seurat. This standalone portfolio demo follows Cairn’s guided analysis interface, from quality control to gene expression.

![Cairn clustering and UMAP](embedding.png)

## Try the workflow

1. **Quality control** — Compare the distributions and scatter plot. At the default 5% mitochondrial cutoff, 2,638 cells pass all filters. Try 3% and inspect the new count.
2. **Normalization and PCA** — Check where the standard deviations begin to flatten on the elbow plot. Review the genes with large positive and negative loadings.
3. **Clustering and UMAP** — Switch resolutions, select a cluster and compare MS4A1 with CD79A and CD3D. The table shows the fraction of cells expressing a gene and the mean log-normalized value, including zeros.
4. **Markers & labels** — Choose **Find markers & annotate** after clustering. Inspect positive markers for each cluster and click a gene to see it on the UMAP. Review suggested cell types, type your own labels or leave uncertain clusters out. Apply labels to group cells by type, then switch back to the original cluster numbers. Export the marker table or one label per cell as CSV. Recomputing an upstream step clears dependent labels.

[Explore markers on the live site](https://cairn-demo-t74o.onrender.com/)

![Cairn marker discovery and manual annotation](markers.png)

All three modes use the same [browser marker analysis](public/markers.mjs) on the current QC-passing cells and cluster assignments. A background worker compares each cluster with all other cells using a two-sided Wilcoxon rank-sum normal approximation with tie and continuity corrections. It applies Bonferroni correction across 13,714 genes per comparison. Groups need at least three cells on each side. Filters show positive markers with adjusted P ≤ 0.05, initially detected in at least 25% of the cluster with average log₂ fold change ≥ 0.25. The fold change uses linear normalized counts with one pseudocount per group. Results are exploratory because the same data defined the clusters.

Cell type suggestions use a small PBMC marker panel with at least two enriched genes, a check for conflicting signatures and a CD3D check for NK versus cytotoxic T cells. Suggestions are provisional. The demo stores applied labels in memory and preserves the original cluster IDs. It does not provide reference-based annotation or project persistence.

The [reference explorer](public/reference.html) adds differential-expression tables, 99 genes and CSV exports for a separate, fixed analysis. These markers describe the reference clusters only. One donor cannot establish differences across donors.

![Cairn quality control](preview.png)

## How it works

**Fast analysis** runs in a Web Worker with scran.js and WebAssembly. All 11 analysis parameters are editable. The worker prepares PCA while you review QC and starts clustering while you inspect the elbow plot. Changing resolution reuses the existing UMAP, so you can compare partitions without moving the points.

The fast path uses library-size normalization, variance residuals for feature selection, scaled PCA, a 20-neighbor shared nearest-neighbor graph, multilevel clustering and 200 UMAP epochs. Gene expression is displayed on a natural log1p scale.

**Seurat in R** runs the full workflow locally via webR. Seurat uses different feature selection, graph and embedding algorithms. Expect different clusters and coordinates. A cold Chromium run with webR 0.6.1, R 4.6.0 and Seurat 5.6.0 took about three minutes. This mode requires access to the [WebAssembly R package repository](https://repo.r-wasm.org/).

**Saved results** offers nine native Seurat 5.2.1 runs for low-memory devices. It supports three mitochondrial cutoffs and three resolutions.

## Run locally

Use Node.js 22 or 24. No local R installation or database is required to run the demo.

```sh
npm ci
npm test
npm start
```

Open [fast analysis](http://localhost:3000/), [Seurat in R](http://localhost:3000/?compute=browser) or [saved results](http://localhost:3000/?compute=saved). With Playwright for Python and Chromium installed, run `python tests/browser.py` for the default workflow or add `--live` to test webR.

## Hosting

[Render Blueprint](render.yaml) builds static files in `dist/`. The local Express server is for development only. The production site needs HTTPS and the cross-origin isolation headers in the Blueprint for the WebAssembly worker. No backend, database, credentials or keep-alive requests are required.

## Reproduce the data

With Seurat, digest and jsonlite installed in R, run the following from the repository root.

```sh
Rscript analysis/prepare.R
Rscript analysis/export-browser.R
Rscript analysis/presets.R
Rscript analysis/build.R
npm test
```

[Preparation](analysis/prepare.R) verifies the 10x archive and creates the input object. [Saved runs](analysis/live.R) and [browser R](public/browser.R) both use strict QC thresholds, log-normalization, scaled variable features, PCA, graph clustering and UMAP. The default settings use 2,000 variable features, PCs 1–10 and resolution 0.5. Reapplying QC starts from the original counts and clears downstream results.

The [reference workflow](analysis/build.R) compares each cluster against all other cells using Wilcoxon tests and reports up to eight positive markers per cluster by log₂ fold change with Bonferroni-adjusted P < 0.05. See [native R versions](analysis/session.txt).

## Credits

Derived from [3k PBMCs from a Healthy Donor](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0), 10x Genomics, Cell Ranger 1.1.0, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived data include QC metrics, filtered cells, embeddings, cluster assignments, markers and selected normalized expression values. Analysis follows the [Seurat PBMC3k tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html).
