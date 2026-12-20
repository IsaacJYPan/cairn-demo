import * as s from "scran.js";
const load = async (url) => (await fetch(url)).json();
let input, genes, raw, normalized;
async function init() {
  if (raw) return;
  const res = await fetch("/counts.bin.gz");
  const stream = res.body.pipeThrough(new DecompressionStream("gzip"));
  const [bytes, g, q] = await Promise.all([
    new Response(stream).arrayBuffer(),
    load("/genes.json"),
    load("/input.json"),
    s.initialize({ numberOfThreads: 1 }),
  ]);
  genes = g;
  input = q.qc;
  const offsets = new Uint32Array(bytes, 0, input.length + 1);
  const n = offsets[input.length];
  raw = s.initializeSparseMatrixFromSparseArrays(
    genes.length,
    input.length,
    new Uint16Array(bytes, offsets.byteLength + 2 * n, n),
    new Uint16Array(bytes, offsets.byteLength, n),
    offsets,
    { byRow: false },
  );
}
let index, graph, embedding, dimensions, embeddingKey, expression, components;
function releaseGraph() {
  graph?.free();
  index?.free();
  graph = index = embedding = dimensions = embeddingKey = null;
}
function processCells(p) {
  releaseGraph();
  normalized?.free();
  progress("Normalizing counts and selecting variable genes…");
  const kept = input.flatMap((c, i) =>
    c.genes > p.minGenes &&
    c.genes < p.maxGenes &&
    c.mt < p.mt &&
    c.umi > p.counts
      ? [i]
      : [],
  );
  const subset = s.subsetColumns(raw, kept);
  normalized = s.normalizeCounts(subset, {
    sizeFactors: kept.map((i) => input[i].umi / p.scale),
  });
  subset.free();
  const variances = s.modelGeneVariances(normalized);
  const features = s.chooseHvgs(variances, {
    number: p.variable,
    minimum: -Infinity,
  });
  variances.free();
  progress("Computing principal components…");
  const pca = s.runPca(normalized, {
    features,
    numberOfPCs: p.pcs,
    scale: true,
  });
  const names = genes.filter((_, i) => features[i]);
  const rot = pca.rotation();
  components = pca.principalComponents();
  pca.free();
  // Measure sample SD from the cell scores, in column-major order.
  const sd = Array.from({ length: p.pcs }, (_, j) => {
    let sum = 0,
      squares = 0;
    for (let i = j; i < components.length; i += p.pcs) {
      const v = components[i];
      sum += v;
      squares += v * v;
    }
    return Math.sqrt((squares - (sum * sum) / kept.length) / (kept.length - 1));
  });
  const loadings = Array.from({ length: 5 }, (_, i) => {
    const offset = i * names.length;
    const sorted = names
      .map((g, j) => [g, rot[offset + j]])
      .sort((a, b) => b[1] - a[1]);
    return [...sorted.slice(0, 4), ...sorted.slice(-4).reverse()]
      .map(([g]) => g)
      .join(", ");
  });
  expression = {};
  for (const g of [
    "CD3D",
    "MS4A1",
    "LYZ",
    "NKG7",
    "PPBP",
    "CD79A",
    "CD8A",
    "IL7R",
    "FCGR3A",
    "GNLY",
  ]) {
    expression[g] = Array.from(
      normalized.row(genes.indexOf(g)),
      (v) => v * Math.LN2,
    );
  }
  return { cells: kept.length, sd, loadings };
}

function cluster(p) {
  const cells = components.length / p.pcs;
  if (dimensions !== p.dims) {
    releaseGraph();
    progress("Building the shared nearest-neighbor graph…");
    const data = components.filter((_, i) => i % p.pcs < p.dims);
    index = s.buildNeighborSearchIndex(data, {
      numberOfDims: p.dims,
      numberOfCells: cells,
    });
    graph = s.buildSnnGraph(index, { neighbors: 20 });
    dimensions = p.dims;
  }
  const groups = s.clusterGraph(graph, { multiLevelResolution: p.resolution });
  const ids = Array.from(groups.membership());
  groups.free();
  const key = JSON.stringify([p.neighbors, p.distance]);
  if (embeddingKey !== key) {
    progress("Initializing UMAP…");
    const umap = s.initializeUmap(index, {
      neighbors: p.neighbors,
      minDist: p.distance,
      epochs: 200,
    });
    try {
      while (umap.currentEpoch() < umap.totalEpochs()) {
        umap.run({ runTime: 150 });
        progress(
          "Computing UMAP · " +
            umap.currentEpoch() +
            " / " +
            umap.totalEpochs() +
            " epochs",
        );
      }
      const { x, y } = umap.extractCoordinates();
      embedding = Array.from(x, (v, i) => [v, y[i]]);
      embeddingKey = key;
    } finally {
      umap.free();
    }
  }
  return { cells, ids, xy: embedding, expression };
}
function progress(text) {
  postMessage({ progress: text });
}
self.onmessage = async ({ data: { stage, p } }) => {
  try {
    await init();
    postMessage({
      result:
        stage === "init"
          ? true
          : stage === "pca"
            ? processCells(p)
            : cluster(p),
    });
  } catch (e) {
    postMessage({ error: e.message || String(e) });
  }
};
