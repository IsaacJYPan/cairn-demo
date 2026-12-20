const $ = (selector) => document.querySelector(selector);
const canvas = $("canvas"),
  ctx = canvas.getContext("2d");
const colors = [
  "#187f78",
  "#7860c9",
  "#e37c36",
  "#3489cf",
  "#ca5086",
  "#8c9f26",
  "#bc5442",
  "#369fa8",
  "#956540",
  "#4959ac",
  "#a249b9",
  "#55753b",
  "#c7911c",
  "#587383",
  "#9e3145",
];
const fmt = (n) => n.toLocaleString("en-US");
const percent = (n) => (100 * n).toFixed(1) + "%";
function button(text, action, active) {
  const b = document.createElement("button");
  b.textContent = text;
  if (active !== undefined) b.setAttribute("aria-pressed", active);
  b.onclick = action;
  return b;
}
$("#about").onclick = () => $("dialog").showModal();
const data = await fetch("pbmc.json")
  .then((r) => r.json())
  .catch(() => {
    $("#stat").textContent = "Could not load results. Reload to retry.";
    throw Error("PBMC data unavailable");
  });
const { qc, keep, umap, runs, expression } = data;
const cells = qc.filter((_, i) => keep[i]);
const genes = Object.keys(expression).sort();
let mode = "clusters",
  gene = "MS4A1",
  selected = null,
  points = [],
  exportRows = [];
const run = () => runs[$("#res").value];
const qcMode = () => mode === "quality";
const feature = () => mode === "features";
const groupName = (id) => "Cluster " + id;
function switchMode(next) {
  mode = next;
  if (mode !== "clusters") selected = null;
  render();
}
for (const name of ["clusters", "features", "quality"])
  $("#" + name).onclick = () => switchMode(name);
$("#reset").onclick = () => {
  gene = "MS4A1";
  selected = null;
  $("#res").value = "0.5";
  switchMode("clusters");
};
$("#res").onchange = () => {
  selected = null;
  render();
};
function showGene(g) {
  gene = g;
  switchMode("features");
}
function focusGroup(id) {
  selected = selected === id ? null : id;
  mode = "clusters";
  render();
}
function render() {
  const { markers, ids } = run();
  for (const name of ["clusters", "features", "quality"])
    $("#" + name).setAttribute("aria-pressed", name === mode);
  $("#setting").hidden = qcMode();
  $("#stat").innerHTML =
    "<b>" +
    fmt(cells.length) +
    " cells</b>" +
    markers.length +
    " clusters · " +
    fmt(qc.length) +
    " input cells";
  const list = $("#list"),
    details = $("#details");
  list.replaceChildren();
  details.replaceChildren();
  $("#side").textContent = qcMode()
    ? "Quality control"
    : "Clusters · " + markers.length;
  if (qcMode()) {
    list.innerHTML =
      "<div><p><b>" +
      fmt(cells.length) +
      " retained</b> (" +
      percent(cells.length / qc.length) +
      ")</p><p>" +
      fmt(qc.length - cells.length) +
      " excluded</p><p>Cells passed with 201–2,499 detected genes and less than 5% mitochondrial counts.</p><p>High mitochondrial fractions can indicate cell stress. These cutoffs apply to this example only.</p></div>";
  } else {
    markers.forEach((_, id) => {
      const n = ids.filter((x) => x === id).length;
      const b = button(groupName(id), () => focusGroup(id), selected === id);
      b.innerHTML =
        '<i style="background:' +
        colors[id] +
        '"></i>' +
        groupName(id) +
        "<span>" +
        fmt(n) +
        " · " +
        percent(n / cells.length) +
        "</span>";
      list.append(b);
    });
    if (feature()) {
      const select = document.createElement("select");
      select.setAttribute("aria-label", "Gene");
      genes.forEach((g) => select.add(new Option(g, g, false, g === gene)));
      select.onchange = () => showGene(select.value);
      details.append(
        "Gene",
        select,
        "Detected in " +
          percent(expression[gene].filter((x) => x > 0).length / cells.length) +
          " of cells",
      );
    }
  }
  $("#caption").textContent = qcMode()
    ? "Teal cells passed QC. Orange cells were excluded."
    : feature()
      ? "Gray = undetected · Darker purple = higher log-normalized expression"
      : "UMAP · Select a cell or cluster to inspect markers. Select again to clear.";
  table();
  draw();
}
function table() {
  const { markers, ids } = run();
  let headers, rows, heading, note;
  if (qcMode()) {
    heading = "Quality metrics";
    note = "Medians before and after filtering.";
    headers = ["Population", "Cells", "Genes", "UMIs", "Mitochondrial"];
    const median = (a) => {
      a.sort((x, y) => x - y);
      return (
        (a[Math.floor((a.length - 1) / 2)] + a[Math.floor(a.length / 2)]) / 2
      );
    };
    rows = [qc, cells].map((a, i) => [
      i ? "Retained" : "Input",
      a.length,
      ...["genes", "umi", "mt"].map(
        (k) => +median(a.map((c) => c[k])).toFixed(2),
      ),
    ]);
    headers[4] += " (%)";
  } else if (feature()) {
    heading = gene + " expression";
    note =
      "Means include cells with zero expression. Select a cluster to inspect its markers.";
    headers = [
      "Cluster",
      "Cells",
      "Detected",
      "Mean log-normalized expression",
    ];
    rows = markers
      .map((_, id) => {
        const v = expression[gene].filter((x, i) => ids[i] === id);
        return [
          id,
          v.length,
          percent(v.filter((x) => x > 0).length / v.length),
          (v.reduce((a, b) => a + b, 0) / v.length).toFixed(3),
        ];
      })
      .sort((a, b) => b[3] - a[3]);
  } else {
    heading =
      selected === null
        ? "Top markers by cluster"
        : groupName(selected) + " markers";
    note =
      "Select a gene to map its expression. Positive markers ranked by log₂ fold change against all other cells (adjusted P < 0.05).";
    headers = [
      "Gene",
      "Cluster",
      "Log₂ FC",
      "Detected in cluster",
      "Detected outside",
      "Adjusted P",
    ];
    rows = markers.flatMap((m, id) =>
      (selected === null ? m.slice(0, 1) : selected === id ? m : []).map(
        (x) => [
          x.gene,
          id,
          x.avg_log2FC.toFixed(2),
          percent(x["pct.1"]),
          percent(x["pct.2"]),
          x.p_val_adj === 0 ? "≈ 0" : x.p_val_adj.toExponential(2),
        ],
      ),
    );
    if (!rows.length) note = "No markers met the significance threshold.";
  }
  $("#title").textContent = heading;
  $("#note").textContent = note;
  exportRows = [headers, ...rows];
  $("thead").replaceChildren();
  $("tbody").replaceChildren();
  exportRows.forEach((row, r) => {
    const tr = document.createElement("tr");
    row.forEach((v, c) => {
      const td = document.createElement(r ? "td" : "th");
      if (r && !c && !qcMode())
        td.append(
          feature()
            ? button(groupName(v), () => focusGroup(v))
            : button(v, () => showGene(v)),
        );
      else td.textContent = v;
      tr.append(td);
    });
    $(r ? "tbody" : "thead").append(tr);
  });
}
function draw() {
  $("#tip").hidden = true;
  const w = canvas.clientWidth,
    h = canvas.clientHeight;
  canvas.width = w * 2;
  canvas.height = h * 2;
  ctx.scale(2, 2);
  ctx.fillStyle = "white";
  ctx.fillRect(0, 0, w, h);
  const { ids, markers } = run();
  const xy = qcMode() ? qc.map((c) => [c.genes, c.mt]) : umap;
  const range = (a) =>
    qcMode() ? [0, Math.max(...a)] : [Math.min(...a), Math.max(...a)];
  const [x0, x1] = range(xy.map((p) => p[0])),
    [y0, y1] = range(xy.map((p) => p[1]));
  const sx = (w - 92) / (x1 - x0),
    sy = (h - 92) / (y1 - y0);
  const scale = Math.min(sx, sy);
  const X = (x) => w / 2 + 13 + (x - (x0 + x1) / 2) * (qcMode() ? sx : scale);
  const Y = (y) => h / 2 - 3 - (y - (y0 + y1) / 2) * (qcMode() ? sy : scale);
  ctx.font = "12px system-ui";
  ctx.fillStyle = "#4c6366";
  ctx.textAlign = "center";
  ctx.fillText(qcMode() ? "Detected genes" : "UMAP 1", w / 2, h - 6);
  ctx.save();
  ctx.translate(14, h / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText(qcMode() ? "Mitochondrial (%)" : "UMAP 2", 0, 0);
  ctx.restore();
  ctx.strokeStyle = "#d8e2e1";
  ctx.beginPath();
  ctx.moveTo(36, 28);
  ctx.lineTo(36, h - 30);
  ctx.lineTo(w - 14, h - 30);
  ctx.stroke();
  if (qcMode()) {
    ctx.setLineDash([4, 4]);
    ctx.strokeStyle = "#698283";
    ctx.beginPath();
    for (const x of [200, 2500]) {
      ctx.moveTo(X(x), 28);
      ctx.lineTo(X(x), h - 30);
      ctx.fillText(x, X(x), h - 17);
    }
    ctx.moveTo(36, Y(5));
    ctx.lineTo(w - 14, Y(5));
    ctx.fillText("5", 28, Y(5) + 4);
    ctx.stroke();
    ctx.setLineDash([]);
  }
  const values = expression[gene],
    max = Math.max(...values);
  points = xy.map(([x, y], i) => ({ x: X(x), y: Y(y), i, id: ids[i] }));
  if (feature()) points.sort((a, b) => values[a.i] - values[b.i]);
  for (const { x, y, i, id } of points) {
    const color = qcMode()
      ? keep[i]
        ? "#178573"
        : "#e16b27"
      : feature()
        ? values[i]
          ? "hsl(262 69% " + (82 - (53 * values[i]) / max) + "%)"
          : "#d8dfe3"
        : selected === null || selected === id
          ? colors[id]
          : "#dfe5e6";
    ctx.fillStyle = color;
    ctx.globalAlpha = 0.82;
    ctx.beginPath();
    ctx.arc(x, y, w < 460 ? 2.1 : 2.9, 0, Math.PI * 2);
    ctx.fill();
  }
  ctx.globalAlpha = 1;
  if (mode === "clusters")
    markers.forEach((_, id) => {
      if (selected !== null && selected !== id) return;
      const members = points.filter((p) => p.id === id);
      const center = (k) =>
        members.reduce((sum, p) => sum + p[k], 0) / members.length;
      const cx = center("x"),
        cy = center("y");
      const offset = members.length < 75 ? (cx < w / 2 ? -25 : 25) : 0;
      const x = cx + offset,
        y = cy;
      if (offset) {
        ctx.strokeStyle = colors[id];
        ctx.beginPath();
        ctx.moveTo(cx, cy);
        ctx.lineTo(x, y);
        ctx.stroke();
      }
      ctx.fillStyle = "#fff";
      ctx.beginPath();
      ctx.arc(x, y, 11, 0, Math.PI * 2);
      ctx.fill();
      ctx.strokeStyle = colors[id];
      ctx.stroke();
      ctx.fillStyle = "#142f35";
      ctx.font = "bold 12px system-ui";
      ctx.fillText(id, x, y + 4);
    });
  ctx.fillStyle = "#365354";
  ctx.font = "12px system-ui";
  ctx.textAlign = "left";
  ctx.fillText(
    "PBMC3k  /  " +
      (qcMode()
        ? "QC"
        : (feature() ? gene + "  /  " : "") +
          "Resolution " +
          $("#res").value +
          (selected !== null ? "  /  Cluster " + selected : "")),
    36,
    17,
  );
}
function nearest(e) {
  let d = 144,
    hit;
  for (const p of points) {
    const dist = (p.x - e.offsetX) ** 2 + (p.y - e.offsetY) ** 2;
    if (dist <= d) {
      d = dist;
      hit = p;
    }
  }
  return hit;
}
canvas.onpointermove = (e) => {
  const p = nearest(e),
    tip = $("#tip");
  tip.hidden = !p;
  if (!p) return;
  const cell = (qcMode() ? qc : cells)[p.i];
  tip.innerHTML =
    (qcMode() ? (keep[p.i] ? "Retained" : "Excluded") : groupName(p.id)) +
    "<br>" +
    fmt(cell.genes) +
    " genes · " +
    fmt(cell.umi) +
    " UMIs<br>" +
    cell.mt.toFixed(2) +
    "% mitochondrial" +
    (feature() ? "<br>" + gene + " " + expression[gene][p.i] : "");
  tip.style.left =
    Math.max(0, Math.min(p.x + 10, canvas.clientWidth - tip.offsetWidth)) +
    "px";
  tip.style.top = Math.max(0, p.y - tip.offsetHeight - 8) + "px";
};
canvas.onpointerleave = () => ($("#tip").hidden = true);
canvas.onclick = (e) => {
  const p = nearest(e);
  if (p && !qcMode()) focusGroup(p.id);
};
function download(url, ext) {
  const a = document.createElement("a");
  a.href = url;
  a.download =
    "pbmc3k-" +
    (qcMode()
      ? "qc"
      : (feature() ? gene : "clusters") +
        "-r" +
        $("#res").value +
        (selected === null ? "" : "-c" + selected)) +
    "." +
    ext;
  a.click();
}
$("#save").onclick = () => download(canvas.toDataURL(), "png");
$("#csv").onclick = () => {
  const csv = exportRows
    .map((row) =>
      row.map((x) => '"' + String(x).replaceAll('"', '""') + '"').join(","),
    )
    .join("\r\n");
  download("data:text/csv;charset=utf-8," + encodeURIComponent(csv), "csv");
};
render();
new ResizeObserver(draw).observe(canvas);
