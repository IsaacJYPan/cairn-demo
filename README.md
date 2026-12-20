# Cairn · PBMC3k analysis

Explore 2,700 human peripheral blood mononuclear cells with Seurat. This standalone portfolio demo follows Cairn’s guided analysis interface, from quality control to gene expression.

![Cairn clustering and UMAP](embedding.png)

## Try the workflow

1. **Quality control** — Compare the distributions and scatter plot. At the default 5% mitochondrial cutoff, 2,638 cells pass all filters. Try 3% and inspect the new count.
2. **Normalization and PCA** — Check where the standard deviations begin to flatten on the elbow plot. Review the genes with large positive and negative loadings.
3. **Clustering and UMAP** — Switch resolutions, select a cluster and compare MS4A1 with CD79A and CD3D. The table shows the fraction of cells expressing a gene and the mean log-normalized value, including zeros.

The [reference explorer](public/reference.html) adds differential-expression tables, 99 genes and CSV exports for a separate, fixed analysis. These markers describe the reference clusters only. One donor cannot establish differences across donors.

![Cairn quality control](preview.png)

## Two ways to explore

| | Guided demo | Run Seurat in browser |
|---|---|---|
| Computation | Nine saved Seurat 5.2.1 runs | R and Seurat in a webR worker |
| Controls | Three mitochondrial cutoffs and three resolutions | QC, normalization, variable features, PCA, neighbors, resolution and UMAP distance |
| Startup | Opens with the original QC distributions | Downloads WebAssembly and R packages when you apply QC |
| Storage | Bundled results, optionally cached in Neon | Analysis objects stay in browser memory until reset or reload |

Browser mode is experimental. A Chromium test with webR 0.6.1, R 4.6.0 and Seurat 5.6.0 took about three minutes from a cold start through UMAP. The default pipeline retained 2,638 cells and found nine clusters. Use a recent desktop browser, a reliable connection and several minutes for the first run. The package repository at [r-wasm.org](https://repo.r-wasm.org/) must be reachable. Results can differ across Seurat versions and platforms. The server never executes user-supplied R.

## Run locally

Use Node.js 22 or 24. No local R installation or database is required to use either view.

```sh
npm ci
npm test
npm start
```

Open [the guided demo](http://localhost:3000/) or [browser mode](http://localhost:3000/?compute=browser). The Express service serves frontend assets and exposes a read-only endpoint for the nine presets. It accepts no uploads.
With Playwright for Python and Chromium installed, run `python tests/browser.py` for the guided workflow. Add `--live` to download the R packages and exercise the browser analysis.

## Deploy on Render

Use **New → Blueprint** with [render.yaml](render.yaml). The Blueprint requests a free Node web service. Free services can sleep when idle. For Neon, supply the pooled connection URL with TLS as the server-only `DATABASE_URL` secret. Use a dedicated database or branch with permission to create the `cairn_presets` table. The cache holds only public Seurat results. Without the secret, or if the database is unavailable, the server reads the bundled files directly. To omit Neon entirely, remove the optional environment variable section before applying the Blueprint.

## Reproduce the data

With Seurat, digest and jsonlite installed in R, run the following from the repository root.

```sh
Rscript analysis/prepare.R
Rscript analysis/presets.R
Rscript analysis/build.R
npm test
```

[Preparation](analysis/prepare.R) verifies the 10x archive and creates the input object. [Saved runs](analysis/live.R) and [browser R](public/browser.R) both use strict QC thresholds, log-normalization, scaled variable features, PCA, graph clustering and UMAP. The default settings use 2,000 variable features, PCs 1–10 and resolution 0.5. Reapplying QC starts from the original counts and clears downstream results.

The [reference workflow](analysis/build.R) compares each cluster against all other cells using Wilcoxon tests and reports up to eight positive markers per cluster by log₂ fold change with Bonferroni-adjusted P < 0.05. See [native R versions](analysis/session.txt).

## Credits

Derived from [3k PBMCs from a Healthy Donor](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0), 10x Genomics, Cell Ranger 1.1.0, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived data include QC metrics, filtered cells, embeddings, cluster assignments, markers and selected normalized expression values. Analysis follows the [Seurat PBMC3k tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html).
