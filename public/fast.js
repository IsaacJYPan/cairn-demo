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
  worker.onmessage = ({ data }) => {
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
    pending?.reject(Error("Unable to load computation worker"));
    stop();
  };
  progress("Preparing PBMC3k on your device…");
  worker.ready = job("init");
  return worker.ready;
}
export function prepare() {
  try {
    init().catch(stop);
  } catch {
    stop();
  }
}
function cached(stage, key, create) {
  const previous = stage === "pca" ? lastPca : lastMap;
  if (previous?.key === key) return previous.task;
  if (previous?.running) stop();
  const next = { key, running: true };
  next.task = create().finally(() => {
    next.running = false;
  });
  if (stage === "pca") lastPca = next;
  else lastMap = next;
  return next.task;
}
function compute(stage, p) {
  const { dims, neighbors, distance, resolution, ...base } = p;
  const key = JSON.stringify(base);
  if (lastMap?.running && lastMap.base !== key) stop();
  // Reuse an in-flight embedding for a resolution-only change.
  if (
    stage === "cluster" &&
    lastMap?.running &&
    lastMap.key !== JSON.stringify(p)
  ) {
    const previous = JSON.parse(lastMap.key);
    if (
      previous.dims === dims &&
      previous.neighbors === neighbors &&
      previous.distance === distance
    ) {
      return lastMap.task.then(() => compute(stage, p));
    }
    stop();
  }
  const pcs = cached("pca", key, async () => {
    await init();
    return job("pca", p);
  });
  if (stage === "pca") return pcs;
  const map = cached("cluster", JSON.stringify(p), async () => {
    await pcs;
    return job("cluster", p);
  });
  lastMap.base = key;
  return map;
}
export function anticipate(stage, p) {
  compute(stage, { ...p }).catch(() => {});
}
export async function run(stage, p, notify) {
  report = notify;
  if (phase) notify(phase);
  try {
    return await compute(stage, { ...p });
  } catch (error) {
    stop();
    throw error;
  } finally {
    report = () => {};
  }
}
