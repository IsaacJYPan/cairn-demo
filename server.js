const express = require("express");
const { Pool } = require("pg");
const { rateLimit } = require("express-rate-limit");
const { readFile } = require("node:fs/promises");
const app = express();
app.disable("x-powered-by");
if (process.env.RENDER) app.set("trust proxy", 1);
app.get("/health", (_, res) => res.send("ok"));
app.use(express.static("public"));
app.get("/plotly.js", (_, res) =>
  res.sendFile(require.resolve("plotly.js-dist-min")),
);
app.use("/fonts", express.static("node_modules/@fontsource/public-sans/files"));
app.use("/webr", express.static("node_modules/webr/dist"));
const db = process.env.DATABASE_URL
  ? new Pool({
      connectionString: process.env.DATABASE_URL,
      max: 3,
      connectionTimeoutMillis: 8000,
      query_timeout: 10000,
    })
  : null;
db?.on("error", (e) => console.error("Postgres error", e.code));
let ready;
async function preset(key) {
  const file = () => readFile("presets/" + key + ".json", "utf8");
  if (!db) return file();
  try {
    ready ??= db.query(
      "CREATE TABLE IF NOT EXISTS cairn_presets (id text PRIMARY KEY, result jsonb NOT NULL)",
    );
    await ready;
    const id = "v1/" + key;
    const { rows } = await db.query(
      "SELECT result FROM cairn_presets WHERE id=$1",
      [id],
    );
    if (rows.length) return rows[0].result;
    const data = await file();
    await db.query(
      "INSERT INTO cairn_presets VALUES ($1,$2) ON CONFLICT DO NOTHING",
      [id, data],
    );
    return data;
  } catch (e) {
    ready = undefined;
    console.warn("Using bundled result", e.code);
    return file();
  }
}
app.get(
  "/api/preset/:key",
  rateLimit({ windowMs: 60000, limit: 60 }),
  async (req, res) => {
    const { key } = req.params;
    if (!/^(3|5|10)-(0\.2|0\.5|1)$/.test(key)) return res.sendStatus(400);
    const result = await preset(key);
    res.set("Cache-Control", "public, max-age=3600").type("json").send(result);
  },
);
app.listen(process.env.PORT || 3000, "0.0.0.0");
