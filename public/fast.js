// Serialize jobs in a worker. A new upstream setting invalidates its descendants.
let worker, lastPca, lastMap, pending;
function stop() {
  worker?.terminate();
  worker = lastPca = lastMap = null;
  pending?.reject(new Error("Settings changed"));
  pending = null;
}
function job(stage, p) {
  return new Promise((resolve, reject) => {
    pending = { resolve, reject };
    worker.postMessage({ stage, p });
  });
}
let report = () => {};
let phase = "";
function progress(text) {
  phase = text;
  report(text);
}
function init() {
  if (worker) return worker.ready;
  if (!crossOriginIsolated)
    throw Error("This browser requires an isolated page");
  worker = new Worker("/worker.js", { type: "module" });
  const owner = worker;
  worker.onmessage = ({ data }) => {
    if (owner !== worker) return;
    if (data.progress) {
      progress(data.progress);
      return;
    }
    const current = pending;
    pending = null;
    if (data.error) current.reject(Error(data.error));
    else current.resolve(data.result);
  };
  worker.onerror = () => {
    if (owner !== worker) return;
    pending?.reject(Error("Unable to load computation worker"));
    stop();
  };
  progress("Preparing PBMC3k on your device…");
  worker.ready = job("init");
  return worker.ready;
}
// Only the latest queued request matters. Let an active job finish so settings
// changed during startup cannot cancel the shared WebAssembly download.
let queue = Promise.resolve();
let generation = 0;
function schedule(stage, p) {
  const id = ++generation;
  const task = queue.then(async () => {
    await init();
    if (id !== generation) return;
    if (stage === "init") return;
    const { dims, neighbors, distance, resolution, ...base } = p;
    const key = JSON.stringify(base);
    if (lastPca?.key !== key) {
      lastMap = null;
      lastPca = null;
      const result = await job("pca", p);
      lastPca = { key, result };
    }
    if (stage === "pca") return lastPca.result;
    if (id !== generation) return;
    const mapKey = JSON.stringify(p);
    if (lastMap?.key !== mapKey) {
      const result = await job("cluster", p);
      lastMap = { key: mapKey, result };
    }
    return lastMap.result;
  });
  queue = task.catch(() => stop());
  return task;
}
export function prepare() {
  schedule("init", {});
}
export function anticipate(stage, p) {
  schedule(stage, { ...p });
}
export async function run(stage, p, notify) {
  report = notify;
  if (phase) notify(phase);
  try {
    return await schedule(stage, { ...p });
  } finally {
    report = () => {};
  }
}
