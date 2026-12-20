const test = require("node:test");
const assert = require("node:assert/strict");
const fs = require("node:fs");

test("changing parameters during download keeps the worker and uses the latest inputs", async () => {
  const calls = [];
  let finish;
  class Worker {
    postMessage({ stage, p }) {
      calls.push(stage);
      if (stage === "init")
        finish = () => this.onmessage({ data: { result: true } });
      else queueMicrotask(() => this.onmessage({ data: { result: p } }));
    }
    terminate() {
      throw Error("Worker terminated during download");
    }
  }
  const code = fs.readFileSync("public/fast.js", "utf8");
  const api = await import(
    "data:text/javascript;base64," + Buffer.from(code).toString("base64")
  );
  globalThis.Worker = Worker;
  globalThis.crossOriginIsolated = true;
  try {
    api.prepare();
    await new Promise((resolve) => setImmediate(resolve));
    api.anticipate("pca", { pcs: 30 });
    const result = api.run("pca", { pcs: 20 }, () => {});
    finish();
    assert.equal((await result).pcs, 20);
    await api.run("cluster", { pcs: 20, resolution: 0.5 }, () => {});
    await api.run("cluster", { pcs: 20, resolution: 1 }, () => {});
    assert.deepEqual(calls, ["init", "pca", "cluster", "cluster"]);
  } finally {
    delete globalThis.Worker;
    delete globalThis.crossOriginIsolated;
  }
});
