import test from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { gunzipSync } from "node:zlib";
import { analyze, suggest } from "../public/markers.mjs";
const read = (name) => JSON.parse(readFileSync("public/" + name + ".json"));
test("PBMC markers and expression follow the exact cell assignments", () => {
  const ref = read("pbmc");
  const genes = read("genes");
  const b = gunzipSync(readFileSync("public/counts.bin.gz"));
  const offsets = new Uint32Array(b.buffer, b.byteOffset, 2701);
  const n = offsets[2700];
  const indices = new Uint16Array(
    b.buffer,
    b.byteOffset + offsets.byteLength,
    n,
  );
  const counts = new Uint16Array(
    b.buffer,
    b.byteOffset + offsets.byteLength + 2 * n,
    n,
  );
  const columns = ref.keep.flatMap((v, i) => (v ? [i] : []));
  const { ids, markers } = ref.runs["0.5"];
  const { result, expression } = analyze({
    columns,
    ids,
    genes,
    counts,
    indices,
    offsets,
    scale: 10000,
  });
  for (const { id, rows } of result) {
    const fraction =
      ids.reduce(
        (n, x, i) => n + Number(x === id && ref.expression.CD3D[i] > 0),
        0,
      ) / ids.filter((x) => x === id).length;
    if (id === 4)
      assert.equal(suggest(rows, fraction)?.name, "Cytotoxic T cells");
    if (id === 6) assert.equal(suggest(rows, fraction)?.name, "NK cells");
    const first = markers[id][0];
    if (!first) continue;
    const hit = rows.find((r) => r.gene === first.gene);
    assert.ok(hit, first.gene);
    assert.ok(Math.abs(hit.fc - first.avg_log2FC) < 0.001);
    assert.ok(Math.abs(hit.inside - first["pct.1"]) < 0.001);
  }
  assert.ok(
    expression("MS4A1").every(
      (v, i) => Math.abs(v - ref.expression.MS4A1[i]) < 0.0001,
    ),
  );
});
test("changing cluster assignments changes the marker and leaves a constant gene out", () => {
  const n = 40,
    columns = Array.from({ length: n }, (_, i) => i);
  const offsets = columns.map((i) => i * 2).concat(n * 2);
  const indices = columns.flatMap((i) => [i < 20 ? 0 : 1, 2]);
  const inputs = {
    genes: ["A", "B", "C"],
    counts: Array(n * 2).fill(1),
    indices,
    offsets,
    columns,
    scale: 10000,
  };
  for (const first of [0, 1]) {
    const ids = columns.map((i) => (i < 20 ? first : 1 - first));
    const { result } = analyze({ ...inputs, ids });
    assert.deepEqual(
      result[first].rows.map((r) => r.gene),
      ["A"],
    );
    assert.deepEqual(
      result[1 - first].rows.map((r) => r.gene),
      ["B"],
    );
  }
  assert.throws(() => analyze({ ...inputs, ids: [1] }), /alignment/);
  assert.equal(suggest([]), null);
});
