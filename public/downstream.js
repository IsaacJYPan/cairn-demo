import { suggest } from "./markers.mjs";
const $ = (s) => document.querySelector(s);
const pct = (x) => (x * 100).toFixed(1) + "%";
function csv(file, rows) {
  const content = rows
    .map((row) =>
      row
        .map((value) => {
          let s = String(value);
          if (/^\s*[=+@-]/.test(s)) s = "'" + s;
          return '"' + s.replaceAll('"', '""') + '"';
        })
        .join(","),
    )
    .join("\r\n");
  const link = document.createElement("a");
  link.href = URL.createObjectURL(new Blob([content], { type: "text/csv" }));
  link.download = file + ".csv";
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 1000);
}
export function createDownstream({
  run,
  columns,
  scale,
  barcodes,
  colors,
  showGene,
  showLabels,
}) {
  const worker = new Worker("/marker-worker.js", { type: "module" });
  let groups,
    problem,
    status = "Loading expression counts…",
    selected = 0,
    threshold = 25,
    fold = 0.25;
  const labels = new Map(),
    omitted = new Set();
  let annotations = null;
  function update() {
    if (!$("#marker-status")) return;
    $("#marker-status").textContent = problem || status;
    if (groups) draw();
  }
  worker.onmessage = ({ data }) => {
    if (data.error) {
      problem = "Unable to calculate markers. Return to clustering and retry.";
      update();
      return;
    }
    if (data.gene) {
      showGene(data.gene, data.values);
      return;
    }
    if (data.result) {
      groups = data.result;
      status = "Compared " + groups.length + " clusters across 13,714 genes.";
      groups.forEach((g) => {
        const cd3d =
          run.ids.reduce(
            (n, id, i) => n + Number(id === g.id && run.expression.CD3D[i] > 0),
            0,
          ) / g.size;
        g.hint = suggest(g.rows, cd3d);
      });
    } else
      status =
        "Testing " +
        data.done.toLocaleString("en-US") +
        " of " +
        data.total.toLocaleString("en-US") +
        " genes…";
    update();
  };
  worker.onerror = () => {
    problem = "Marker analysis failed. Return to clustering and retry.";
    update();
  };
  worker.postMessage({ ids: run.ids, scale, columns });
  const filtered = (g) =>
    g.rows.filter((r) => r.inside >= threshold / 100 && r.fc >= fold);
  function mount(form, out) {
    form.innerHTML =
      '<h2>Find markers</h2><p>Compare each cluster with all other retained cells.</p><div id="marker-status" role="status"></div>';
    out.innerHTML =
      "<article><h2>Cluster markers</h2><p>Positive markers are ranked by average log₂ fold change. You can keep exploring the UMAP during the calculation.</p></article>";
    update();
  }
  function draw() {
    const form = $("form");
    form.innerHTML = `<h2>Find markers</h2><p>Each cluster versus all other cells</p>
 <label>Cluster<select id="group"></select></label>
 <label>Minimum detected in cluster (%)<input id="minimum" type="number" value="${threshold}" min="5" max="100" required></label>
 <label>Minimum log₂ fold change<input id="fold" type="number" min="0" max="20" step="any" required value="${fold}"></label>
 <button type="button" class="primary" id="filter">Update markers</button>
 <button type="button" id="jump">Annotate clusters ↓</button>
 <button type="button" id="export">Export markers CSV</button>
 <p>Two-sided Wilcoxon rank-sum test with tie and continuity corrections. Bonferroni-adjusted P ≤ 0.05 per cluster. Exploratory results from one donor.</p>
 <div id="marker-status" role="status"></div>`;
    $("#marker-status").textContent = status;
    groups.forEach((g, i) =>
      $("#group").add(
        new Option(
          "Cluster " + g.id + " · " + g.size + " cells",
          i,
          false,
          i === selected,
        ),
      ),
    );
    $("#group").onchange = (e) => {
      selected = Number(e.target.value);
      table();
    };
    $("#filter").onclick = () => {
      if (!form.reportValidity()) return;
      threshold = Number($("#minimum").value);
      fold = Number($("#fold").value);
      table();
      hints();
    };
    $("#jump").onclick = () =>
      $("#annotation").scrollIntoView({ block: "start" });
    $("#export").onclick = () =>
      csv("cairn-markers", [
        [
          "cluster",
          "gene",
          "avg_log2FC",
          "fraction_in",
          "fraction_out",
          "adjusted_p",
        ],
        ...groups.flatMap((g) =>
          filtered(g).map((r) => [
            g.id,
            r.gene,
            r.fc,
            r.inside,
            r.outside,
            r.p,
          ]),
        ),
      ]);
    $("#output").innerHTML = `<article id="marker-list"></article>
 <article id="annotation"><h2>Annotate clusters</h2>
 <p>Review top markers and enter a cell type. Suggestions use a small PBMC panel independent of the display filters. Check for mixed populations. Leave uncertain groups out. Cluster numbers are preserved.</p>
 <div class="table-wrap"><table><thead><tr><th>Cluster</th><th>Cells</th><th>Top markers</th><th>Cell type</th><th>Leave out</th></tr></thead><tbody></tbody></table></div>
 <div class="choices"><button id="apply" class="primary">Apply labels to UMAP</button><button id="download">Export cell labels CSV</button></div><p id="label-status" role="status"></p></article>`;
    for (const [i, g] of groups.entries()) {
      const row = $("#annotation tbody").insertRow();
      row.innerHTML = `<td><button class="inspect"><i style="background:${colors[i % colors.length]}"></i>${g.id}</button></td><td>${g.size}</td><td class="hints"></td>
 <td><input maxlength="80" placeholder="Cell type" aria-label="Label for cluster ${g.id}"><div class="support"></div></td>
 <td><input type="checkbox" aria-label="Leave out cluster ${g.id}"></td>`;
      row.querySelector(".inspect").onclick = () => {
        selected = i;
        $("#group").value = i;
        table();
        $("#marker-list").scrollIntoView({ block: "start" });
      };
      const [field, skip] = row.querySelectorAll("input");
      field.value = labels.get(g.id) || "";
      field.disabled = skip.checked = omitted.has(g.id);
      field.oninput = () => labels.set(g.id, field.value);
      skip.onchange = () => {
        field.disabled = skip.checked;
        if (skip.checked) omitted.add(g.id);
        else omitted.delete(g.id);
      };
      const support = row.querySelector(".support");
      if (g.hint) {
        const b = document.createElement("button");
        b.className = "suggestion";
        b.textContent = "Use " + g.hint.name;
        b.onclick = () => {
          skip.checked = false;
          skip.onchange();
          field.value = g.hint.name;
          field.oninput();
        };
        support.append(
          b,
          document.createTextNode(" · " + g.hint.hits.join(", ")),
        );
      } else support.textContent = "No clear suggestion";
    }
    $("#download").disabled = !annotations;
    $("#download").onclick = () =>
      csv("cairn-cell-types", [
        ["barcode", "cluster", "cell_type"],
        ...run.ids.map((id, i) => [barcodes[i], id, annotations.get(id) || ""]),
      ]);
    $("#apply").onclick = () => {
      const next = new Map();
      for (const g of groups) {
        const value = labels.get(g.id)?.trim();
        if (omitted.has(g.id) || !value) continue;
        if (/[<>\x00-\x1f]/.test(value)) {
          $("#label-status").textContent =
            "Use plain text without angle brackets.";
          return;
        }
        next.set(g.id, value);
      }
      if (!next.size) {
        $("#label-status").textContent =
          "Enter at least one cell type or choose a suggestion.";
        return;
      }
      annotations = next;
      showLabels(next);
    };
    $("#label-status").textContent = annotations
      ? "CSV contains the last applied labels. Apply again after editing."
      : "Labels stay in this tab. Empty labels and excluded groups remain unassigned.";
    table();
    hints();
  }
  function hints() {
    document.querySelectorAll(".hints").forEach((cell, i) => {
      cell.textContent =
        filtered(groups[i])
          .slice(0, 5)
          .map((r) => r.gene)
          .join(", ") || "—";
    });
  }
  function table() {
    const group = groups[selected],
      rows = filtered(group);
    $("#marker-list").innerHTML =
      `<div class="heading"><h2>Cluster ${group.id} markers</h2><span>${rows.length} genes · ${group.size} cells</span></div>
 <p>${rows.length ? "Select a gene to view expression on your UMAP. Showing the top " + Math.min(10, rows.length) + ". The CSV includes all passing genes across clusters." : group.size < 3 || run.ids.length - group.size < 3 ? "At least three cells are needed in each comparison group." : "No genes pass these thresholds."}</p>
 <div class="table-wrap"><table><thead><tr><th>Gene</th><th>Avg log₂ FC</th><th>In cluster</th><th>Outside</th><th>Adjusted P</th></tr></thead><tbody></tbody></table></div>`;
    for (const r of rows.slice(0, 10)) {
      const row = $("#marker-list tbody").insertRow();
      const b = document.createElement("button");
      b.textContent = r.gene;
      b.onclick = () => worker.postMessage({ gene: r.gene });
      row.insertCell().append(b);
      for (const v of [
        r.fc.toFixed(2),
        pct(r.inside),
        pct(r.outside),
        r.p === 0 ? "≈ 0" : r.p.toExponential(2),
      ])
        row.insertCell().textContent = v;
    }
  }
  return { mount, dispose: () => worker.terminate() };
}
