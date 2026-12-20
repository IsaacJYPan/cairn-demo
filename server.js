const express = require("express");
const app = express();
app.use((req, res, next) => {
  res.set({
    "Cross-Origin-Opener-Policy": "same-origin",
    "Cross-Origin-Embedder-Policy": "require-corp",
  });
  next();
});
app.use(express.static("dist"));
app.listen(process.env.PORT || 3000);
