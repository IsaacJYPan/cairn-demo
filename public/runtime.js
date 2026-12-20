let ready;
async function start(progress) {
  progress("Starting R in your browser…");
  const { WebR } = await import("/webr/webr.js");
  const r = new WebR({ baseUrl: location.origin + "/webr/" });
  await r.init();
  progress(
    "Downloading Seurat and dependencies. The first run can take several minutes.",
  );
  await r.installPackages(["Seurat"]);
  progress("Loading Seurat and the PBMC3k counts…");
  for (const [url, path] of [
    ["/pbmc.rds.gz", "/tmp/pbmc.gz"],
    ["/browser.R", "/tmp/browser.R"],
  ]) {
    const response = await fetch(url);
    if (!response.ok) throw Error("Missing analysis file");
    await r.FS.writeFile(path, new Uint8Array(await response.arrayBuffer()));
  }
  await r.evalRVoid('source("/tmp/browser.R")');
  return r;
}
export async function run(stage, p, progress) {
  ready ??= start(progress);
  const r = await ready;
  progress("Running Seurat on this device…");
  await r.FS.writeFile(
    "/tmp/settings.json",
    new TextEncoder().encode(JSON.stringify({ stage, p })),
  );
  return JSON.parse(await r.evalRString("runStep()"));
}
