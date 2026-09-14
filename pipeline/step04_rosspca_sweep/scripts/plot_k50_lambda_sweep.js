#!/usr/bin/env node
/*
 * Plot the Step04 k=50 model-selection figure.
 *
 * Input is results/step04_rosspca_sweep/summary/
 * combined_model_selection_points.tsv. The plot displays median fixed-point
 * PR core size versus median retained squared-coordinate fraction for Step04
 * candidates and the ordinary PCA baseline. By default, the selected marker is chosen from
 * random-initialized Step04 fits by normalized Euclidean distance to the
 * upper-left corner of the fixed plotting window:
 *
 *   x_min = 14.5, x_max = 27.5
 *   y_min = 0.013, y_max = 0.056
 *
 * The historical selected point is k50_ls1_seed021_random_normalized.
 */
const fs = require("fs");
const path = require("path");
let createCanvas;
try {
  ({ createCanvas } = require("@napi-rs/canvas"));
} catch (_err) {
  const home = process.env.HOME || "";
  const fallbackNodeModules =
    process.env.CODEX_NODE_MODULES ||
    path.join(
      home,
      ".cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules"
    );
  ({ createCanvas } = require(path.join(fallbackNodeModules, "@napi-rs/canvas")));
}

const root = path.resolve(__dirname, "..", "..", "..");
const step04Results = path.join(root, "results", "step04_rosspca_sweep");
const figureDir = path.join(step04Results, "figures");

const selectionPoints =
  process.env.SELECTION_POINTS ||
  path.join(step04Results, "summary", "combined_model_selection_points.tsv");

const outPng =
  process.env.OUT_PNG || path.join(figureDir, "Figure_S1.png");
const selectedFitTag = process.env.SELECTED_FIT_TAG || "auto_upper_left";

function readTsv(file) {
  const text = fs.readFileSync(file, "utf8").trim();
  if (!text) return [];
  const lines = text.split(/\r?\n/);
  const header = lines[0].split("\t");
  return lines.slice(1).map((line) => {
    const parts = line.split("\t");
    const row = {};
    header.forEach((key, i) => {
      row[key] = parts[i] ?? "";
    });
    return row;
  });
}

function numberOrNull(value) {
  if (value === "" || value == null) return null;
  const parsed = Number(value);
  return Number.isFinite(parsed) ? parsed : null;
}

function mulberry32(seed) {
  return function rand() {
    let t = (seed += 0x6d2b79f5);
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function normalJitter(seed, scale) {
  const rand = mulberry32(seed);
  return () => {
    const u1 = Math.max(rand(), 1e-9);
    const u2 = Math.max(rand(), 1e-9);
    return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2) * scale;
  };
}

function hexToRgba(hex, alpha = 1) {
  const clean = hex.replace("#", "");
  const r = parseInt(clean.slice(0, 2), 16);
  const g = parseInt(clean.slice(2, 4), 16);
  const b = parseInt(clean.slice(4, 6), 16);
  return `rgba(${r},${g},${b},${alpha})`;
}

function drawMarker(ctx, x, y, marker, size, fill, stroke = null, lineWidth = 1) {
  ctx.save();
  ctx.beginPath();
  if (marker === "circle") {
    ctx.arc(x, y, size, 0, 2 * Math.PI);
  } else if (marker === "square") {
    ctx.rect(x - size, y - size, size * 2, size * 2);
  } else if (marker === "diamond") {
    ctx.moveTo(x, y - size * 1.2);
    ctx.lineTo(x + size * 1.2, y);
    ctx.lineTo(x, y + size * 1.2);
    ctx.lineTo(x - size * 1.2, y);
    ctx.closePath();
  }
  if (fill) {
    ctx.fillStyle = fill;
    ctx.fill();
  }
  if (stroke) {
    ctx.strokeStyle = stroke;
    ctx.lineWidth = lineWidth;
    ctx.stroke();
  }
  ctx.restore();
}

function legendText(ctx, text, x, y, font = "30px Arial") {
  ctx.font = font;
  ctx.textAlign = "left";
  ctx.textBaseline = "middle";
  ctx.fillStyle = "#222222";
  ctx.fillText(text, x, y);
}

const rows = readTsv(selectionPoints)
  .filter((r) => Number(r.k) === 50)
  .map((r) => ({
    fitTag: r.fit_tag,
    modelType: r.model_type,
    lambda: numberOrNull(r.lambda_score),
    init: r.init,
    seed: numberOrNull(r.seed),
    x: Number(r.median_core_size),
    y: Number(r.median_energy_retained),
  }));

const randomRows = rows.filter(
  (r) => r.modelType === "rosspca" && r.init === "random_normalized"
);
const pcaInitRows = rows.filter((r) => r.modelType === "rosspca" && r.init === "pca");
const densePcaRows = rows.filter((r) => r.modelType === "ordinary_pca");

const lambdas = [0.01, 0.1, 0.5, 1.0];
const colors = new Map([
  [0.01, "#332288"],
  [0.1, "#117733"],
  [0.5, "#DDCC77"],
  [1.0, "#CC6677"],
]);

const scale = 3;
const width = 1900;
const height = 1280;
const canvas = createCanvas(width * scale, height * scale);
const ctx = canvas.getContext("2d");
ctx.scale(scale, scale);

const margin = { left: 230, right: 430, top: 42, bottom: 132 };
const plotW = width - margin.left - margin.right;
const plotH = height - margin.top - margin.bottom;

// Use a compact display window around the model-selection cloud while leaving
// visible padding for the lowest retained squared-coordinate fraction point.
const xMin = 14.5;
const xMax = 27.5;
const yMin = 0.013;
const yMax = 0.056;
const xScale = (x) => margin.left + ((x - xMin) / (xMax - xMin)) * plotW;
const yScale = (y) => margin.top + (1 - (y - yMin) / (yMax - yMin)) * plotH;
const xTicks = [15, 17, 19, 21, 23, 25, 27];
const yTicks = [0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055];

function distanceToUpperLeft(row) {
  const xNorm = (row.x - xMin) / (xMax - xMin);
  const yGapNorm = (yMax - row.y) / (yMax - yMin);
  return Math.sqrt(xNorm * xNorm + yGapNorm * yGapNorm);
}

let selected = null;
if (selectedFitTag === "auto_upper_left") {
  selected = randomRows
    .slice()
    .sort((a, b) => distanceToUpperLeft(a) - distanceToUpperLeft(b))[0];
} else if (selectedFitTag.toLowerCase() !== "none") {
  selected = rows.find((r) => r.fitTag === selectedFitTag);
  if (!selected) {
    throw new Error(`Selected fit tag was not found in ${selectionPoints}: ${selectedFitTag}`);
  }
}

ctx.fillStyle = "white";
ctx.fillRect(0, 0, width, height);

ctx.font = "32px Arial";
ctx.textBaseline = "middle";
ctx.textAlign = "center";

ctx.strokeStyle = "#d7d7d7";
ctx.lineWidth = 1.2;
for (const x of xTicks) {
  const px = xScale(x);
  ctx.beginPath();
  ctx.moveTo(px, margin.top);
  ctx.lineTo(px, margin.top + plotH);
  ctx.stroke();
}
for (const y of yTicks) {
  const py = yScale(y);
  ctx.beginPath();
  ctx.moveTo(margin.left, py);
  ctx.lineTo(margin.left + plotW, py);
  ctx.stroke();
}

ctx.strokeStyle = "#222222";
ctx.lineWidth = 2.2;
ctx.beginPath();
ctx.moveTo(margin.left, margin.top);
ctx.lineTo(margin.left, margin.top + plotH);
ctx.lineTo(margin.left + plotW, margin.top + plotH);
ctx.stroke();

ctx.fillStyle = "#222222";
ctx.font = "34px Arial";
for (const x of xTicks) {
  const px = xScale(x);
  ctx.beginPath();
  ctx.moveTo(px, margin.top + plotH);
  ctx.lineTo(px, margin.top + plotH + 9);
  ctx.stroke();
  ctx.fillText(String(x), px, margin.top + plotH + 36);
}
for (const y of yTicks) {
  const py = yScale(y);
  ctx.beginPath();
  ctx.moveTo(margin.left - 9, py);
  ctx.lineTo(margin.left, py);
  ctx.stroke();
  ctx.textAlign = "right";
  ctx.fillText(y.toFixed(3), margin.left - 18, py);
  ctx.textAlign = "center";
}

ctx.font = "38px Arial";
ctx.fillText("Median fixed-point PR core size", margin.left + plotW / 2, height - 48);
ctx.save();
ctx.translate(48, margin.top + plotH / 2);
ctx.rotate(-Math.PI / 2);
ctx.fillText("Median retained squared-coordinate fraction", 0, 0);
ctx.restore();

for (const lam of lambdas) {
  const lamRows = randomRows.filter((r) => r.lambda === lam);
  const jitter = normalJitter(Math.round(lam * 1000) + 17, 0.055);
  for (const row of lamRows) {
    drawMarker(
      ctx,
      xScale(row.x + jitter()),
      yScale(row.y),
      "circle",
      8,
      hexToRgba(colors.get(lam), 0.36)
    );
  }
}

for (const row of pcaInitRows) {
  drawMarker(
    ctx,
    xScale(row.x),
    yScale(row.y),
    "square",
    16,
    "white",
    colors.get(row.lambda),
    4.2
  );
}
for (const row of densePcaRows) {
  drawMarker(ctx, xScale(row.x), yScale(row.y), "diamond", 16, "white", "#111111", 3.2);
}
if (selected) {
  drawMarker(ctx, xScale(selected.x), yScale(selected.y), "circle", 25, null, "#D62728", 5.0);
}

const legX = width - 360;
let legY = margin.top + 36;
legendText(ctx, "lambda_score", legX, legY, "32px Arial");
legY += 42;
for (const lam of lambdas) {
  drawMarker(ctx, legX + 15, legY, "circle", 10, colors.get(lam));
  legendText(ctx, `${lam === 1 ? "1" : lam}`, legX + 40, legY, "30px Arial");
  legY += 38;
}

const typeX = width - 360;
let typeY = margin.top + 270;
legendText(ctx, "Point type", typeX, typeY, "32px Arial");
typeY += 42;
drawMarker(ctx, typeX + 16, typeY, "circle", 10, "#bdbdbd");
legendText(ctx, "random-initialized", typeX + 44, typeY, "30px Arial");
typeY += 38;
drawMarker(ctx, typeX + 16, typeY, "square", 11, "white", "#666666", 3.0);
legendText(ctx, "PCA-initialized", typeX + 44, typeY, "30px Arial");
typeY += 38;
drawMarker(ctx, typeX + 16, typeY, "diamond", 11, "white", "#111111", 2.4);
legendText(ctx, "dense PCA", typeX + 44, typeY, "30px Arial");
typeY += 38;
drawMarker(ctx, typeX + 16, typeY, "circle", 14, null, "#D62728", 3.0);
legendText(ctx, "selected", typeX + 44, typeY, "30px Arial");

fs.mkdirSync(figureDir, { recursive: true });
const pngBuffer = canvas.toBuffer("image/png");
fs.writeFileSync(outPng, pngBuffer);
console.log(`Read ${rows.length} k=50 model-selection points from ${selectionPoints}`);
console.log(`Random-init points: ${randomRows.length}`);
console.log(`PCA-init points: ${pcaInitRows.length}`);
console.log(`Dense PCA points: ${densePcaRows.length}`);
if (selected) {
  console.log(
    `Selected marker: ${selected.fitTag} x=${selected.x.toFixed(3)} y=${selected.y.toFixed(6)}`
  );
} else {
  console.log("Selected marker: none");
}
console.log(`Wrote ${outPng}`);
