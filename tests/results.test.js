const test = require("node:test");
const assert = require("node:assert/strict");
const { qc, keep, umap, runs, expression } = require("../public/pbmc.json");

test("QC flags match the documented thresholds", () => {
  assert.equal(qc.length, 2700);
  assert.deepEqual(
    keep,
    qc.map((c) => c.genes > 200 && c.genes < 2500 && c.mt < 5),
  );
  assert.equal(keep.filter(Boolean).length, 2638);
});
test("UMAP, gene vectors and partitions cover all retained cells", () => {
  const n = keep.filter(Boolean).length;
  assert.equal(umap.length, n);
  assert.ok(
    umap.every((pair) => pair.length === 2 && pair.every(Number.isFinite)),
  );
  assert.ok(expression.MS4A1.some((x) => x > 0));
  for (const v of Object.values(expression)) {
    assert.equal(v.length, n);
    assert.ok(v.every((x) => Number.isFinite(x) && x >= 0));
  }
  assert.deepEqual(Object.keys(runs).sort(), ["0.2", "0.5", "1"]);
  for (const { ids, markers } of Object.values(runs)) {
    assert.equal(ids.length, n);
    assert.deepEqual(new Set(ids), new Set(markers.map((_, id) => id)));
    for (const group of markers) {
      assert.ok(group.length <= 8);
      group.forEach((m, i) => {
        assert.ok(expression[m.gene]);
        assert.ok(m.p_val_adj < 0.05 && m.avg_log2FC > 0);
        if (i) assert.ok(group[i - 1].avg_log2FC >= m.avg_log2FC);
      });
    }
  }
});
