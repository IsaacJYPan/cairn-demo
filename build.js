const fs = require("node:fs");
const path = require("node:path");
const copy = (from, to) => fs.cpSync(from, "dist/" + to, { recursive: true });
copy("public", "");
copy("presets", "presets");
copy("node_modules/plotly.js-dist-min/plotly.min.js", "plotly.js");
copy("node_modules/webr/dist", "webr");
for (const weight of [400, 600]) {
  const file = "public-sans-latin-" + weight + "-normal.woff2";
  copy("node_modules/@fontsource/public-sans/files/" + file, "fonts/" + file);
}
for (const dep of [
  "webr",
  "scran.js",
  "wasmarrays.js",
  "@fontsource/public-sans",
  "plotly.js-dist-min",
]) {
  const dir = "node_modules/" + dep;
  const license = fs.readdirSync(dir).find((name) => /^license/i.test(name));
  if (license) copy(path.join(dir, license), "licenses/" + dep + ".txt");
}
require("esbuild").buildSync({
  entryPoints: ["worker.js"],
  bundle: true,
  format: "esm",
  external: ["./wasm/scran.js"],
  outfile: "dist/worker.js",
  minify: true,
});
copy("node_modules/scran.js/browser/wasm", "wasm");
