import { qcPlot, elbowPlot, PLOT_TABS } from "./cairn-plots.js";
const showPoints = { mt: true, features: true, counts: true };
const opacity = { mt: 0.65, features: 0.65, counts: 0.65, scatter: 0.65 };
const axes = ["nCount_RNA", "percent.mt"];
const webgl = !!document.createElement("canvas").getContext("webgl2");
import { createDownstream } from "./downstream.js";
let downstream,
  annotations,
  byType = false;
function invalidate() {
  downstream?.dispose();
  downstream = annotations = null;
  byType = false;
}
function returnToMap() {
  step = 2;
  selected = null;
  render();
  $(".workspace").scrollIntoView({ block: "start" });
}
const $ = (s) => document.querySelector(s);
const fmt = (n) => n.toLocaleString("en-US");
const stages = ["qc", "pca", "cluster"];
const titles = [
  "Quality control",
  "Normalization & PCA",
  "Clustering & UMAP",
  "Markers & labels",
];
const labels = ["Apply QC", "Run normalization & PCA", "Run clustering & UMAP"];
const fields = [
  [
    ["minGenes", "Minimum genes per cell", 200, 0, 2500, 1],
    ["maxGenes", "Maximum genes per cell", 2500, 1000, 6000, 1],
    ["mt", "Maximum mitochondrial counts (%)", 5, 0.5, 30, 0.5],
    ["counts", "Minimum RNA counts per cell", 0, 0, 20000, 100],
  ],
  [
    ["scale", "Normalization scale factor", 10000, 1000, 100000, 1000],
    ["variable", "Variable genes", 2000, 500, 3000, 500],
    ["pcs", "Principal components to compute", 30, 10, 50, 5],
  ],
  [
    ["dims", "Principal components to use", 10, 2, 50, 1],
    ["resolution", "Clustering resolution", 0.5, 0.1, 1.2, 0.1],
    ["neighbors", "UMAP neighbors", 30, 5, 50, 5],
    ["distance", "UMAP minimum distance", 0.3, 0, 0.8, 0.1],
  ],
];
const presets = { mt: [3, 5, 10], resolution: [0.2, 0.5, 1] };
const p = Object.fromEntries(
  fields.flat().map(([key, , value]) => [key, value]),
);
const results = [];
let step = 0,
  metric = 0,
  fit = true,
  filtered = false,
  gene = "",
  selected = null,
  busy = false;
const colors = [
  "#387b87",
  "#e5a253",
  "#8b7db3",
  "#d77283",
  "#69a48e",
  "#6a9ccd",
  "#b4a146",
  "#c38a69",
  "#8094a4",
  "#a676b1",
  "#6b8c53",
  "#bc6570",
];
import * as fast from "./fast.js";
const mode = new URLSearchParams(location.search).get("compute");
const config = {
  live: mode !== "saved",
  fast: mode !== "saved" && mode !== "browser",
};
if (config.fast && crossOriginIsolated) fast.prepare();

const input = await fetch("/input.json")
  .then((r) => r.json())
  .catch(() => {
    $("#message").textContent = "Unable to load PBMC3k. Refresh to retry.";
    throw Error("Load failed");
  });
const { qc } = input;
const retained = () =>
  qc.filter(
    (c) =>
      c.genes > p.minGenes &&
      c.genes < p.maxGenes &&
      c.mt < p.mt &&
      c.umi > p.counts,
  );
const out = $("#output"),
  form = $("form");
function message(text, error = false) {
  $("#message").textContent = text;
  $("#message").className = error ? "error" : "";
}
function stats() {
  const metrics = [
    ["Input cells", fmt(qc.length)],
    results[0]
      ? ["Cells after QC", fmt(results[0].cells)]
      : ["Genes", fmt(input.genes)],
    results[2]
      ? ["Clusters", new Set(results[2].ids).size]
      : results[1]
        ? ["Principal components", results[1].sd.length]
        : ["Analysis status", results[0] ? "QC complete" : "Ready for QC"],
  ];
  $("#stats").innerHTML = metrics
    .map(
      ([k, v]) =>
        "<div>" +
        k +
        '<strong class="' +
        (k === "Analysis status" ? "status" : "") +
        '">' +
        v +
        "</strong></div>",
    )
    .join("");
  $("nav").innerHTML = titles
    .map(
      (t, i) =>
        '<button aria-current="' +
        (i === step ? "step" : "false") +
        '" ' +
        (i > results.length ? "disabled" : "") +
        "><span>" +
        (results[i] ? "✓" : i + 1) +
        "</span>" +
        t +
        "</button>",
    )
    .join("");
  document.querySelectorAll("nav button").forEach(
    (b, i) =>
      (b.onclick = () => {
        step = i;
        render();
      }),
  );
}
function field([k, label, , min, max, inc]) {
  const input =
    '<input name="' +
    k +
    '" type="number" required value="' +
    p[k] +
    '" min="' +
    min +
    '" max="' +
    (k === "dims" ? p.pcs : max) +
    '" step="' +
    inc +
    '" ' +
    (config.live ? "" : "disabled") +
    ">";
  const select =
    presets[k] &&
    '<select name="' +
      k +
      '">' +
      presets[k]
        .map(
          (v) =>
            "<option " + (v === p[k] ? "selected" : "") + ">" + v + "</option>",
        )
        .join("") +
      "</select>";
  return (
    "<label>" + label + (!config.live && select ? select : input) + "</label>"
  );
}
function render() {
  message("");
  stats();
  if (step === 3) {
    out.querySelectorAll(".js-plotly-plot").forEach((el) => Plotly.purge(el));
    if (!downstream) {
      const cells = retained();
      const run = results[2];
      const indices = new Set(cells);
      downstream = createDownstream({
        run,
        columns: qc.flatMap((c, i) => (indices.has(c) ? [i] : [])),
        barcodes: cells.map((c) => c._row),
        scale: p.scale,
        colors,
        showGene(name, values) {
          run.expression[name] = values;
          gene = name;
          returnToMap();
        },
        showLabels(names) {
          annotations = names;
          byType = true;
          gene = "";
          returnToMap();
          message(
            "Labels applied. Switch between cell types and cluster numbers above the UMAP.",
          );
        },
      });
    }
    downstream.mount(form, out);
    return;
  }
  const hint = [
    "Set thresholds using the input QC distributions.",
    "Log-normalize counts, select variable genes, scale and compute principal components.",
    "Choose PCs from the elbow plot and set the clustering resolution.",
  ][step];
  form.innerHTML =
    "<h2>" +
    (step ? titles[step] : "Quality filters") +
    "</h2><p>" +
    hint +
    "</p>" +
    (step === 1
      ? '<label>Normalization method<input disabled value="LogNormalize"></label>'
      : "") +
    fields[step].map(field).join("") +
    (step === 0 ? '<div class="preview"></div>' : "") +
    '<button type="submit">' +
    (config.live
      ? labels[step]
      : ["Apply QC", "View PCA", "View clustering & UMAP"][step]) +
    "</button>" +
    (results[step] && step < 3
      ? step === 2
        ? '<button type="button" id="next" class="primary">Find markers & annotate →</button>'
        : '<button type="button" id="next">Continue to ' +
          (step ? "clustering" : "PCA") +
          " →</button>"
      : "") +
    (step === 0
      ? "<p>Filters apply to the original counts on every run.</p>"
      : "");
  if ($("#next"))
    $("#next").onclick = () => {
      step++;
      render();
    };
  plot();
}
form.oninput = (e) => {
  if (step === 3 || !e.target.name) return;
  invalidate();
  p[e.target.name] = Number(e.target.value);
  if (p.dims > p.pcs) p.dims = p.pcs;
  results.splice(step);
  form.querySelector(".genes")?.remove();
  filtered = false;
  gene = "";
  selected = null;
  $("#next")?.remove();
  stats();
  plot();
  message("Settings changed. Apply this step to update the analysis.");
};
function chart(id, traces, layout = {}, height = 340) {
  const axis = {
    gridcolor: "#e6e9ef",
    zeroline: false,
    automargin: true,
    tickfont: { size: 11 },
  };
  if (!webgl)
    for (const trace of traces)
      if (trace.type === "scattergl") trace.type = "scatter";
  Plotly.newPlot(
    id,
    traces,
    {
      height,
      margin: { l: 55, t: 18, r: 24, b: 48 },
      font: {
        family: "Public, system-ui, sans-serif",
        size: 12,
        color: "#3d434b",
      },
      hoverlabel: { bgcolor: "white", font: { color: "#16191d" } },
      showlegend: false,
      ...layout,
      xaxis: { ...axis, ...layout.xaxis },
      yaxis: { ...axis, ...layout.yaxis },
    },
    {
      displaylogo: false,
      displayModeBar: "hover",
      responsive: true,
      toImageButtonOptions: { scale: 2 },
      modeBarButtonsToRemove: [
        "select2d",
        "lasso2d",
        "zoomIn2d",
        "zoomOut2d",
        "autoScale2d",
      ],
    },
  );
}
function toggle(labels, active, action, cls = "switch") {
  const wrap = document.createElement("div");
  wrap.className = cls;
  labels.forEach((text, i) => {
    const b = document.createElement("button");
    b.type = "button";
    b.textContent = text;
    b.setAttribute("aria-pressed", i === active);
    b.onclick = () => {
      action(i);
      plot();
    };
    wrap.append(b);
  });
  return wrap;
}
function card(title, subtitle) {
  out.querySelectorAll(".js-plotly-plot").forEach((el) => Plotly.purge(el));
  out.innerHTML =
    '<article><div class="heading"><div><h2>' +
    title +
    "</h2>" +
    subtitle +
    '</div></div><div id="charts"></div></article>';
}
function plot() {
  const r = results[step];
  if (!r) form.querySelector(".genes")?.remove();
  if (step === 0) {
    const passed = retained();
    $(".preview").innerHTML =
      "Passing thresholds (preview)<strong>" +
      fmt(passed.length) +
      " <small>/ 2,700</small></strong>";
    $("button[type=submit]").disabled =
      passed.length < 60 || !form.checkValidity();
    const data = filtered ? passed : qc;
    const active = PLOT_TABS[metric].id;
    const view = qcPlot(data, p, active, fit, showPoints, opacity, ...axes);
    card(
      view.title,
      fmt(data.length) +
        " cells" +
        (active === "scatter" ? "" : " · Dashed lines mark filter thresholds"),
    );
    const tabs = toggle(
      PLOT_TABS.map((t) => t.label),
      metric,
      (i) => (metric = i),
      "metric-tabs",
    );
    tabs.setAttribute("role", "group");
    tabs.setAttribute("aria-label", "QC plots");
    $("#charts").before(tabs);
    if (r)
      $("#charts").before(
        toggle(
          ["Input cells", "After QC"],
          +filtered,
          (i) => (filtered = !!i),
          "choices",
        ),
      );
    const controls = document.createElement("div");
    controls.className = "plot-controls";
    $("#charts").before(controls);
    function control(label, el, change) {
      const wrap = document.createElement("label");
      wrap.append(label, el);
      controls.append(wrap);
      el.setAttribute("aria-label", label);
      el.onchange = () => {
        change(el);
        plot();
        out
          .querySelector('[aria-label="' + label + '"]')
          ?.focus({ preventScroll: true });
      };
    }
    if (active === "scatter") {
      axes.forEach((value, i) => {
        const select = document.createElement("select");
        select.add(new Option("RNA counts", "nCount_RNA"));
        select.add(new Option("Genes detected", "nFeature_RNA"));
        select.add(new Option("Mitochondrial RNA", "percent.mt"));
        select.value = value;
        control(i ? "Y axis" : "X axis", select, (el) => (axes[i] = el.value));
      });
    } else {
      for (const [label, checked, change] of [
        ["Fit to 95% + thresholds", fit, (el) => (fit = el.checked)],
        [
          "Show cells",
          showPoints[active],
          (el) => (showPoints[active] = el.checked),
        ],
      ]) {
        control(
          label,
          Object.assign(document.createElement("input"), {
            type: "checkbox",
            checked,
          }),
          change,
        );
      }
      const hidden = view.data[0].y.filter(
        (v) => v > view.layout.yaxis.range?.[1],
      ).length;
      if (hidden) controls.append(fmt(hidden) + " above view");
    }
    if (active === "scatter" || showPoints[active]) {
      const range = Object.assign(document.createElement("input"), {
        type: "range",
        min: 0.05,
        max: 1,
        step: 0.05,
        value: opacity[active],
      });
      control(
        "Point opacity",
        range,
        (el) => (opacity[active] = Number(el.value)),
      );
    }
    chart("charts", view.data, view.layout, 390);
    const hint = document.createElement("p");
    hint.className = "plot-hint";
    hint.textContent = view.hint;
    $("#charts").after(hint);
    return;
  }
  if (step === 1) {
    card(
      "PCA elbow plot",
      "Standard deviation of each computed principal component",
    );
    if (!r) {
      $("#charts").innerHTML =
        '<div class="empty">Complete normalization and PCA to view the elbow plot.</div>';
      return;
    }
    const elbow = elbowPlot(r.sd, p.dims);
    chart("charts", elbow.data, elbow.layout);
    $(".heading").firstElementChild.append(" · Dashed line after PC " + p.dims);
    out.insertAdjacentHTML(
      "beforeend",
      "<article><h2>Leading genes by component</h2><table><tr><th>PC</th><th>Positive and negative loadings</th></tr>" +
        r.loadings
          .map((v, i) => "<tr><td>" + (i + 1) + "</td><td>" + v + "</td></tr>")
          .join("") +
        "</table></article>",
    );
    return;
  }
  if (!r) {
    card("UMAP", "Embedding is available after clustering");
    $("#charts").innerHTML =
      '<div class="empty">Complete clustering to explore cell populations.</div>';
    return;
  }
  const categories = byType
    ? r.ids.map((id) => annotations.get(id) ?? null)
    : r.ids;
  const ids = [...new Set(categories)];
  if (!byType) ids.sort((a, b) => a - b);
  const groupTitle = (id) => (byType ? (id ?? "Unassigned") : "Cluster " + id);
  const color = (j) =>
    ids[j] === null ? "#aab0bb" : colors[j % colors.length];
  const groups = ids.map((id) =>
    categories.flatMap((x, i) => (x === id ? [i] : [])),
  );
  card(
    gene ? gene + " expression" : "UMAP",
    fmt(r.cells) +
      " cells · " +
      ids.length +
      (byType ? " groups · Resolution " : " clusters · Resolution ") +
      p.resolution,
  );
  if (annotations)
    $(".heading").append(
      toggle(["Clusters", "Cell types"], +byType, (i) => {
        byType = !!i;
        selected = null;
      }),
    );
  const names = [
    byType ? "Cell types" : "Clusters",
    ...Object.keys(r.expression),
  ];
  form.querySelector(".genes")?.remove();
  const controls = document.createElement("div");
  controls.className = "genes";
  controls.innerHTML = "<h2>Gene expression</h2>";
  controls.append(
    toggle(
      names,
      gene ? names.indexOf(gene) : 0,
      (i) => {
        gene = i ? names[i] : "";
        selected = null;
      },
      "choices",
    ),
  );
  form.append(controls);
  // Draw higher expression last so nearby zeroes do not cover it.
  const traces = groups.map((indices, j) => {
    const ix = gene
      ? [...indices].sort(
          (a, b) => r.expression[gene][a] - r.expression[gene][b],
        )
      : indices;
    return {
      type: "scatter",
      mode: "markers",
      name: groupTitle(ids[j]),
      hovertemplate:
        "%{fullData.name}<br>UMAP 1: %{x:.2f}<br>UMAP 2: %{y:.2f}" +
        (gene ? "<br>Log RNA: %{marker.color:.3f}" : "") +
        "<extra></extra>",
      x: ix.map((i) => r.xy[i][0]),
      y: ix.map((i) => r.xy[i][1]),
      marker: {
        size: 4,
        opacity: selected === null || selected === j ? 0.85 : 0.09,
        color: gene ? ix.map((i) => r.expression[gene][i]) : color(j),
        coloraxis: gene ? "coloraxis" : undefined,
      },
    };
  });
  chart(
    "charts",
    traces,
    {
      xaxis: { title: { text: "UMAP 1" } },
      yaxis: { title: { text: "UMAP 2" }, scaleanchor: "x" },
      coloraxis: {
        colorscale: [
          [0, "#e2e5ec"],
          [1, "#5529aa"],
        ],
        cmin: 0,
        cmax: gene ? Math.max(0.001, ...r.expression[gene]) : 1,
        colorbar: {
          thickness: 12,
          len: 0.8,
          title: { text: "Log RNA" },
          ...(out.clientWidth < 500
            ? { orientation: "h", y: -0.2, yanchor: "top", len: 1 }
            : {}),
        },
      },
    },
    Math.min(560, Math.max(360, out.clientWidth * 0.63)),
  );
  const legend = toggle(
    ids.map((id, j) => groupTitle(id) + " · " + groups[j].length),
    selected,
    (j) => (selected = selected === j ? null : j),
    "choices",
  );
  Array.from(legend.children).forEach((b, j) =>
    b.insertAdjacentHTML(
      "afterbegin",
      '<i style="background:' + color(j) + '"></i>',
    ),
  );
  $("article").append(legend);
  if (gene) {
    const v = r.expression[gene];
    out.insertAdjacentHTML(
      "beforeend",
      "<article><h2>" +
        gene +
        (byType ? " by cell type" : " by cluster") +
        "</h2><table><tr><th>Group</th><th>Detected</th><th>Mean log-normalized expression</th></tr>" +
        groups
          .map(
            (ix, j) =>
              "<tr><td>" +
              groupTitle(ids[j])
                .replaceAll("&", "&amp;")
                .replaceAll("<", "&lt;") +
              "</td><td>" +
              ((100 * ix.filter((i) => v[i] > 0).length) / ix.length).toFixed(
                1,
              ) +
              "%</td><td>" +
              (ix.reduce((a, i) => a + v[i], 0) / ix.length).toFixed(3) +
              "</td></tr>",
          )
          .join("") +
        "</table></article>",
    );
  }
}
form.onsubmit = async (e) => {
  e.preventDefault();
  if (step === 3) {
    $("#filter")?.click();
    return;
  }
  if (busy) return;
  busy = true;
  $("nav").inert = true;
  $(".workspace").inert = true;
  message(
    config.fast
      ? "Computing on your device…"
      : config.live
        ? "Running Seurat… This may take a few minutes."
        : "Loading saved Seurat results…",
  );
  try {
    let result;
    if (config.live) {
      const { run } = config.fast ? fast : await import("./runtime.js");
      const started = performance.now();
      let phase = "Starting browser analysis…";
      const report = () =>
        message(
          phase +
            " · " +
            Math.round((performance.now() - started) / 1000) +
            " s elapsed",
        );
      const timer = setInterval(report, 1000);
      try {
        result =
          config.fast && step === 0
            ? { cells: retained().length }
            : await run(stages[step], p, (text) => {
                phase = text;
                report();
              });
      } finally {
        clearInterval(timer);
      }
      if (result.cells !== retained().length)
        throw Error("Inconsistent QC result");
      if (step === 1 && result.sd.length !== p.pcs)
        throw Error("Incomplete PCA");
      if (
        step === 2 &&
        (result.xy.length !== result.cells ||
          result.ids.length !== result.cells)
      )
        throw Error("Incomplete embedding");
    } else {
      const response = await fetch(
        "/presets/" + p.mt + "-" + (step === 2 ? p.resolution : 0.5) + ".json",
      );
      if (!response.ok) throw Error("Saved results unavailable. Please retry.");
      const data = await response.json();
      result =
        step === 0
          ? { cells: data.cells }
          : step === 1
            ? { sd: data.sd, loadings: data.loadings, cells: data.cells }
            : data;
    }
    invalidate();
    results.splice(step, 3, result);
    gene = "";
    selected = null;
    filtered = step === 0;
    render();
    message(titles[step] + " complete.");
    if (config.fast && step < 2) fast.anticipate(stages[step + 1], p);
  } catch (err) {
    console.error(err);
    message(
      config.live
        ? "The browser analysis failed. Reset to retry or switch to saved runs."
        : err.message,
      true,
    );
  } finally {
    busy = false;
    $("nav").inert = false;
    $(".workspace").inert = false;
  }
};
$("#reset").onclick = () => location.reload();

const views = [
  [
    "/",
    "Fast analysis",
    "Adjust any parameter. Calculations run on this device with scran.js.",
  ],
  [
    "?compute=browser",
    "Seurat in R",
    "Full Seurat via webR. Apply QC to download R and packages. Allow several minutes on desktop.",
  ],
  [
    "?compute=saved",
    "Saved results",
    "Explore nine saved Seurat runs. Only the mitochondrial cutoff and resolution can change.",
  ],
];
const current = config.fast ? 0 : config.live ? 1 : 2;
$(".info").innerHTML =
  "<span><b>" +
  views[current][1] +
  "</b> · " +
  views[current][2] +
  "</span><div>" +
  views
    .map(([url, title], i) =>
      i === current ? "" : '<a href="' + url + '">' + title + "</a>",
    )
    .join("") +
  "</div>";
render();
if (config.fast && !crossOriginIsolated) {
  message(
    "Fast analysis needs cross-origin isolation. Open the site directly, or choose Seurat in R or Saved results.",
    true,
  );
}
