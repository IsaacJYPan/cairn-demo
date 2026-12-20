import { analyze } from "./markers.mjs";
let expression;
self.onmessage = async ({ data }) => {
  try {
    if (data.gene) {
      postMessage({ gene: data.gene, values: expression(data.gene) });
      return;
    }
    const [genes, response, input] = await Promise.all([
      fetch("/genes.json").then((r) => r.json()),
      fetch("/counts.bin.gz"),
      fetch("/input.json").then((r) => r.json()),
    ]);
    const bytes = await new Response(
      response.body.pipeThrough(new DecompressionStream("gzip")),
    ).arrayBuffer();
    const offsets = new Uint32Array(bytes, 0, input.qc.length + 1);
    const n = offsets[input.qc.length];
    const indices = new Uint16Array(bytes, offsets.byteLength, n);
    const counts = new Uint16Array(bytes, offsets.byteLength + 2 * n, n);
    const output = analyze(
      { ...data, genes, offsets, indices, counts },
      (done, total) => postMessage({ done, total }),
    );
    expression = output.expression;
    postMessage({ result: output.result });
  } catch (err) {
    postMessage({ error: err.message });
  }
};
