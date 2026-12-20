const test = require("node:test");
const assert = require("node:assert/strict");
const { qc } = require("../public/input.json");
for (const mt of [3, 5, 10])
  for (const res of [0.2, 0.5, 1]) {
    test("QC " + mt + "% and resolution " + res, () => {
      const data = require("../presets/" + mt + "-" + res + ".json");
      const n = qc.filter(
        (c) => c.genes > 200 && c.genes < 2500 && c.mt < mt && c.umi > 0,
      ).length;
      assert.equal(data.cells, n);
      assert.equal(data.sd.length, 30);
      assert.equal(data.xy.length, n);
      assert.equal(data.ids.length, n);
      assert.equal(data.loadings.length, 5);
      assert.ok(
        data.xy.every(
          (pair) => pair.length === 2 && pair.every(Number.isFinite),
        ),
      );
      assert.ok(new Set(data.ids).size > 1);
      for (const values of Object.values(data.expression)) {
        assert.equal(values.length, n);
        assert.ok(values.every((x) => Number.isFinite(x) && x >= 0));
      }
    });
  }
