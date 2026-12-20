# Cairn · PBMC3k explorer

Explore how clustering resolution changes the groups you see in human blood cells. This standalone demo of Cairn uses Seurat results from 2,700 cells. It runs in the browser with no sign-in, uploads or server-side R process.

![Cairn showing PBMC3k clusters on a UMAP and their top marker genes](preview.png)

## Try a two-minute analysis

1. Open **QC**. Of 2,700 input cells, 2,638 pass the gene count and mitochondrial filters. Hover over points to inspect the counts.
2. Open **Clusters**. Switch resolution from 0.2 to 1.0. The same cells stay in place while the graph partition changes from 7 to 11 groups.
3. Open **Expression** and look at MS4A1, a B-cell marker. Compare its distribution with CD79A, then CD3D. The table ranks groups by mean log-normalized expression, including zeros.
4. Select a cluster to see its top positive markers. Choose a gene to map it back onto the embedding. Download the current plot as PNG or the displayed table as CSV.

This is an exploratory analysis of one donor. Marker expression can suggest cell identities. It does not establish a diagnosis or a population-level difference.

## How it works

[Seurat analysis](analysis/build.R) → [compact data file](public/pbmc.json) → [browser explorer](public/app.js)

R performs normalization, dimensionality reduction, clustering and marker tests ahead of time. The browser draws the embedding on Canvas, filters selections and computes expression summaries locally. All three resolutions share one UMAP. The explorer ships a curated expression panel plus the reported markers. It cannot recompute the graph or change QC cutoffs.

This repository contains the standalone demo. The full Cairn application is maintained separately.

## Run locally

With Node.js 22+ and Python 3, run the following from the repository root.

```sh
node --test
python3 -m http.server 8080 --directory public
```

Open [localhost:8080](http://localhost:8080). The checked-in results are ready to use.

## Reproduce the results

Install Seurat, jsonlite and digest in R. See [session information](analysis/session.txt) for the versions used. Run `Rscript analysis/build.R` from the repository root, then `node --test`. The script downloads and verifies the source archive and replaces the results and session files. Numerical results can vary with library versions and platforms.

- Retain genes detected in at least three cells. Keep cells with more than 200 and fewer than 2,500 detected genes and under 5% mitochondrial counts.
- Log-normalize to 10,000 counts per cell. Use 2,000 variable features for scaling and PCA, and PCs 1–10 for neighbors and UMAP.
- Run Louvain clustering at resolutions 0.2, 0.5 and 1.0. Test each cluster against the remaining cells with Seurat’s Wilcoxon test (minimum detection fraction 0.25, log₂ fold-change threshold 0.25). Report up to eight positive markers per cluster by descending average log₂ fold change with Bonferroni-adjusted P < 0.05.

## Deploy on Render

In the Render dashboard choose **New → Blueprint**, connect this repository and apply [render.yaml](render.yaml). The static site runs the data checks and serves only `public/`. No database, credentials or persistent disk are required. Add the resulting site URL to the GitHub repository’s **About** section.

## Credits

Derived from [3k PBMCs from a Healthy Donor](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0), 10x Genomics, Cell Ranger 1.1.0, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived data include QC metrics, filtered cells, embeddings, cluster assignments, markers and selected normalized expression values. Analysis follows the [Seurat PBMC3k tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html).
