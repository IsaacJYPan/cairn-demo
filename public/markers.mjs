// Two-sided normal approximation for the Wilcoxon rank-sum statistic.
function twoTailed(z) {
  const x = Math.abs(z) / Math.SQRT2;
  const t = 1 / (1 + 0.5 * x);
  const polynomial = [
    -1.26551223, 1.00002368, 0.37409196, 0.09678418, -0.18628806, 0.27886807,
    -1.13520398, 1.48851587, -0.82215223, 0.17087277,
  ].reduceRight((acc, c) => c + t * acc, 0);
  return Math.min(1, t * Math.exp(-x * x + polynomial));
}
export function analyze(
  { genes, offsets, indices, counts, columns, ids, scale },
  progress = () => {},
) {
  const n = ids.length;
  if (n !== columns.length || !n) throw Error("Cell alignment failed");
  const groups = [...new Set(ids)].sort((a, b) => a - b);
  const membership = ids.map((id) => groups.indexOf(id));
  const sizes = groups.map((id) => ids.filter((x) => x === id).length);
  const rows = groups.map(() => []);
  // Store only detected entries per gene. All zeros share one rank.
  const entries = genes.map(() => []);
  const factors = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    const col = columns[i];
    let total = 0;
    for (let k = offsets[col]; k < offsets[col + 1]; k++) {
      total += counts[k];
      entries[indices[k]].push(i, counts[k]);
    }
    if (!total) throw Error("Missing counts");
    factors[i] = scale / total;
  }
  const detected = new Int32Array(groups.length);
  const sums = new Float64Array(groups.length);
  const ranks = new Float64Array(groups.length);
  for (let g = 0; g < genes.length; g++) {
    if (g % 1000 === 0) progress(g, genes.length);
    const e = entries[g],
      m = e.length / 2;
    if (!m) continue;
    sums.fill(0);
    detected.fill(0);
    let total = 0;
    const values = new Float64Array(m);
    for (let j = 0; j < m; j++) {
      const i = e[2 * j],
        group = membership[i];
      const v = e[j * 2 + 1] * factors[i];
      detected[group]++;
      sums[group] += v;
      total += v;
      values[j] = v;
    }
    if (!detected.some((d, j) => d >= sizes[j] * 0.05)) continue;
    const order = Array.from(values.keys()).sort(
      (a, b) => values[a] - values[b],
    );
    const zeros = n - m;
    let ties = zeros ** 3 - zeros;
    for (let j = 0; j < groups.length; j++)
      ranks[j] = ((sizes[j] - detected[j]) * (zeros + 1)) / 2;
    for (let a = 0; a < m;) {
      let b = a + 1;
      while (b < m && values[order[b]] === values[order[a]]) b++;
      const width = b - a;
      ties += width ** 3 - width;
      const rank = zeros + (a + b + 1) / 2;
      for (let k = a; k < b; k++) ranks[membership[e[2 * order[k]]]] += rank;
      a = b;
    }
    for (let j = 0; j < groups.length; j++) {
      const inside = sizes[j],
        outside = n - inside;
      if (inside < 3 || outside < 3 || detected[j] < inside * 0.05) continue;
      const fc = Math.log2(
        (sums[j] + 1) / inside / ((total - sums[j] + 1) / outside),
      );
      const delta = ranks[j] - (inside * (n + 1)) / 2;
      const variance =
        ((inside * outside) / 12) * (n + 1 - ties / (n * (n - 1)));
      if (fc <= 0 || delta <= 0 || variance <= 0) continue;
      const p = Math.min(
        1,
        genes.length *
          twoTailed(Math.max(0, delta - 0.5) / Math.sqrt(variance)),
      );
      if (p <= 0.05)
        rows[j].push({
          gene: genes[g],
          fc,
          inside: detected[j] / inside,
          outside: (m - detected[j]) / outside,
          p,
        });
    }
  }
  const result = groups.map((id, j) => ({
    id,
    size: sizes[j],
    rows: rows[j].sort((a, b) => b.fc - a.fc),
  }));
  function expression(name) {
    const e = entries[genes.indexOf(name)],
      v = new Float64Array(n);
    for (let i = 0; i < e.length; i += 2)
      v[e[i]] = Math.log1p(e[i + 1] * factors[e[i]]);
    return v;
  }
  return { result, expression };
}

const signatures = [
  ["B cells", "MS4A1 CD79A CD79B CD19 BANK1 CD22"],
  ["T cells", "CD3D CD3E TRAC CD3G LCK IL7R CCR7"],
  ["NK cells", "GNLY KLRD1 KLRF1 NCR1 XCL1 NKG7"],
  ["Monocytes", "LYZ FCN1 CD14 S100A8 S100A9 LST1 CTSS FCGR3A"],
  ["Dendritic cells", "FCER1A CD1C CLEC10A CST3"],
  ["Platelets", "PPBP PF4 GP9 ITGA2B GP1BA"],
  ["Plasma cells", "MZB1 JCHAIN SDC1 TNFRSF17"],
];
export function suggest(rows, cd3d) {
  const matches = signatures
    .map(([name, genes]) => {
      const signature = genes.split(" ");
      const hits = rows.filter(
        (r) =>
          signature.includes(r.gene) &&
          r.fc >= 0.5 &&
          r.inside >= 0.1 &&
          r.inside > r.outside,
      );
      const score = hits.reduce(
        (s, r) => s + Math.min(4, r.fc) * (r.inside - r.outside),
        0,
      );
      return { name, hits: hits.map((r) => r.gene), score };
    })
    .filter((m) => m.hits.length >= 2)
    .sort((a, b) => b.score - a.score);
  if (!matches.length || matches[1]?.score >= matches[0].score * 0.75)
    return null;
  // NK and cytotoxic T cells share several effector genes.
  if (matches[0].name === "NK cells") {
    if (cd3d === undefined || cd3d >= 0.25) {
      const hits = rows
        .filter(
          (r) =>
            ["CD8A", "CD8B", "GZMK", "GZMH", "CCL5"].includes(r.gene) &&
            r.fc >= 0.5 &&
            r.inside >= 0.1 &&
            r.inside > r.outside,
        )
        .map((r) => r.gene);
      if (cd3d >= 0.5 && hits.includes("CD8A") && hits.length >= 2)
        return { name: "Cytotoxic T cells", hits: ["CD3D", ...hits] };
      return null;
    }
    if (!matches[0].hits.some((g) => ["GNLY", "KLRF1", "NCR1"].includes(g)))
      return null;
  }
  return matches[0];
}
