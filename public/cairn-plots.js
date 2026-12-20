// Cairn plot definitions, adapted for the demo's single sample and static client.
const theme = "light";
export function getPlotHoverStyle(theme = "light") {
  const isDark = theme === "dark";
  return {
    bgcolor: isDark ? "#1b1e22" : "#ffffff",
    bordercolor: isDark ? "#30353c" : "#d4d7dd",
    font: {
      color: isDark ? "#e7e9ec" : "#16191d",
      family: '"IBM Plex Sans", system-ui, sans-serif',
      size: 12,
    },
  };
}
const QC_METRICS = {
  "percent.mt": { label: "Mitochondrial RNA", format: ".2f", suffix: "%" },
  nFeature_RNA: { label: "Genes detected", format: ",.0f" },
  nCount_RNA: { label: "RNA counts", format: ",.0f" },
};

function qcMetricLabel(metric) {
  return QC_METRICS[metric]?.label || metric;
}

function qcMetricHover(metric, axis) {
  const {
    label,
    format,
    suffix = "",
  } = QC_METRICS[metric] || { label: metric, format: ".2f" };
  return `${label}: %{${axis}:${format}}${suffix}`;
}

export const PLOT_TABS = [
  { id: "mt", label: "Mitochondrial RNA" },
  { id: "features", label: "Detected genes" },
  { id: "counts", label: "RNA counts" },
  { id: "scatter", label: "Compare two measures" },
];

const quantile = (arr, q) => {
  const s = [...arr].sort((a, b) => a - b);
  return s[Math.min(s.length - 1, Math.floor(q * s.length))];
};
export function qcPlot(
  rows,
  params,
  activePlot,
  zoomY,
  showPoints,
  pointOpacity,
  scatterX,
  scatterY,
) {
  const {
    mt: mtCutoff,
    minGenes: minFeatures,
    maxGenes: maxFeatures,
    counts: minCounts,
  } = params;
  const mtValues = rows.map((c) => c.mt),
    featureValues = rows.map((c) => c.genes),
    countValues = rows.map((c) => c.umi);
  // Stable jitter keeps cells in place when controls change.
  const jitter = rows.map((_, i) => (((i * 0.61803398875) % 1) - 0.5) * 0.4);
  const mtJitter = jitter,
    featureJitter = jitter,
    countJitter = jitter;
  const baseLayout = {
    autosize: true,
    paper_bgcolor: "transparent",
    plot_bgcolor: "transparent",
    font: {
      color: theme === "light" ? "#475569" : "#94a3b8",
      size: 11,
      family: "Inter, system-ui",
    },
    margin: { l: 60, r: 30, t: 20, b: 55 },
    showlegend: false,
    hoverlabel: getPlotHoverStyle(theme),
    hovermode: "closest",
    hoverdistance: 30,
    spikedistance: 30,
    uirevision: `${activePlot}:${zoomY}:single`, // Preserves user zoom across state changes, resets when zoom toggles.
  };

  // "Zoom" fits the axis to the bulk of cells (95th percentile) and the
  // cutoffs, so a long tail (mito up to 100%) does not flatten the violin.
  const yAxis = (title, values, cutoffs) => {
    if (!zoomY || values.length < 20)
      return { title: { text: title }, autorange: true, zeroline: false };
    const top = Math.max(
      quantile(values, 0.95),
      ...cutoffs.filter(Number.isFinite),
    );
    return {
      title: { text: title },
      range: [0, top * 1.08 || 1],
      zeroline: false,
    };
  };

  const seuratViolin = (id, yvals, color, hover, jitteredX) => {
    const points = showPoints[id]
      ? [
          {
            type: "scattergl",
            x: jitteredX,
            y: yvals,
            mode: "markers",
            marker: {
              size: 2,
              opacity: pointOpacity[id],
              color: theme === "light" ? "#000000" : "#ffffff",
            },
            hovertemplate: hover,
            hoverlabel: getPlotHoverStyle(theme),
            showlegend: false,
          },
        ]
      : [];
    const violin = (values, position, name) => ({
      type: "violin",
      x: Array(values.length).fill(position),
      y: values,
      name,
      points: false,
      spanmode: "hard",
      fillcolor: color,
      line: { color: color, width: 2 },
      box: { visible: false },
      meanline: { visible: false },
      hoverinfo: "skip",
      showlegend: false,
    });
    return [violin(yvals, 0), ...points];
  };
  // One violin, or one per sample along the x-axis; cutoff lines span them all.
  const violinXAxis = {
    range: [-0.6, 0.6],
    fixedrange: true,
    showticklabels: false,
  };
  const cutoffLine = (y) => ({
    type: "line",
    x0: -0.5,
    x1: 0.5,
    y0: y,
    y1: y,
    line: { color: "#f43f5e", dash: "dash", width: 2 },
  });

  const getValues = (metric) =>
    metric === "nCount_RNA"
      ? countValues
      : metric === "nFeature_RNA"
        ? featureValues
        : mtValues;

  const plotConfigs = {
    mt: {
      data: [
        ...seuratViolin(
          "mt",
          mtValues,
          "#22c55e",
          `<b>${qcMetricHover("percent.mt", "y")}</b><extra></extra>`,
          mtJitter,
        ),
      ],
      layout: {
        ...baseLayout,
        hovermode: "closest",
        xaxis: violinXAxis,
        yaxis: yAxis("% MT", mtValues, [Number(mtCutoff)]),
        shapes: [cutoffLine(mtCutoff)],
      },
      title: "Mitochondrial RNA per cell",
      color: "#22c55e",
      hint: "A high share often means a damaged or dying cell. Cells on or above the red line are removed.",
    },
    features: {
      data: [
        ...seuratViolin(
          "features",
          featureValues,
          "#a855f7",
          `<b>${qcMetricHover("nFeature_RNA", "y")}</b><extra></extra>`,
          featureJitter,
        ),
      ],
      layout: {
        ...baseLayout,
        hovermode: "closest",
        xaxis: violinXAxis,
        yaxis: yAxis("Genes detected per cell", featureValues, [
          Number(maxFeatures),
        ]),
        shapes: [cutoffLine(minFeatures), cutoffLine(maxFeatures)],
      },
      title: "Genes detected per cell",
      color: "#a855f7",
      hint: "Very few genes can mean an empty droplet; very many can mean two cells captured together. Cells on or outside the red lines are removed.",
    },
    counts: {
      data: [
        ...seuratViolin(
          "counts",
          countValues,
          "#3b82f6",
          `<b>${qcMetricHover("nCount_RNA", "y")}</b><extra></extra>`,
          countJitter,
        ),
      ],
      layout: {
        ...baseLayout,
        hovermode: "closest",
        xaxis: violinXAxis,
        yaxis: yAxis("RNA counts per cell", countValues, [Number(minCounts)]),
        shapes: [cutoffLine(minCounts)],
      },
      title: "RNA counts per cell",
      color: "#3b82f6",
      hint: "Cells with very few RNA molecules are likely empty droplets or debris. Cells on or below the red line are removed.",
    },
    scatter: {
      data: [
        {
          type: "scattergl",
          mode: "markers",
          x: getValues(scatterX),
          y: getValues(scatterY),
          marker: {
            size: 3,
            color: "#f43f5e",
            opacity: pointOpacity["scatter"],
          },
          hovertemplate: `${qcMetricHover(scatterX, "x")}<br>${qcMetricHover(scatterY, "y")}<extra></extra>`,
        },
      ],
      layout: {
        ...baseLayout,
        xaxis: {
          title: {
            text:
              qcMetricLabel(scatterX) +
              (scatterX === "percent.mt" ? " (%)" : ""),
          },
        },
        yaxis: {
          title: {
            text:
              qcMetricLabel(scatterY) +
              (scatterY === "percent.mt" ? " (%)" : ""),
          },
        },
      },
      title: "Two measures side by side",
      color: "#f43f5e",
      hint: "Each dot is a cell. Most cells form one main group; cells that sit apart from it are worth a look.",
    },
  };

  const currentPlot = plotConfigs[activePlot];

  return currentPlot;
}
export function elbowPlot(stdevs, shownDims) {
  const elbowData = [
    {
      type: "scattergl",
      mode: "lines+markers",
      x: stdevs.map((_, i) => i + 1),
      y: stdevs,
      marker: { color: "#6366f1", size: 5 },
      line: { color: "#6366f1", width: 2 },
      hovertemplate:
        "<b>Principal component %{x}</b><br>Standard deviation: %{y:.2f}<extra></extra>",
    },
  ];
  const dimsMarker =
    shownDims && stdevs.length
      ? [
          {
            type: "line",
            xref: "x",
            yref: "paper",
            x0: shownDims + 0.5,
            x1: shownDims + 0.5,
            y0: 0,
            y1: 1,
            line: { color: "#f59e0b", width: 2, dash: "dash" },
          },
        ]
      : [];

  const isDark = theme === "dark";
  const plotText = isDark ? "#94a3b8" : "#475569";
  const plotGrid = isDark ? "#334155" : "#d8e0ea";
  const elbowLayout = {
    autosize: true,
    margin: { l: 48, r: 12, t: 10, b: 48 },
    paper_bgcolor: "transparent",
    plot_bgcolor: "transparent",
    font: { color: plotText, size: 12 },
    hoverlabel: getPlotHoverStyle(theme),
    xaxis: {
      title: { text: "Component" },
      automargin: true,
      gridcolor: plotGrid,
      zeroline: false,
    },
    yaxis: {
      title: { text: "Variation explained (standard deviation)" },
      automargin: true,
      gridcolor: plotGrid,
      zeroline: false,
    },
    showlegend: false,
  };
  const elbowLayoutWithChoice = { ...elbowLayout, shapes: dimsMarker };

  return { data: elbowData, layout: elbowLayoutWithChoice };
}
