// Runs d3plus-shape's largestRect (D. Smilkov's label-placement heuristic)
// on polygons exported by `bench_rr --export`, and writes the rectangles in
// the format read by `bench_rr --eval`.
//
//   node largest_rect.mjs <d3plus-shape dir> polygons.json out.csv aspect
//
// largestRect accepts a single ring, so holes are ignored; its rectangles
// are checked against the full polygon by `bench_rr --eval`. Math.random is
// replaced by a seeded generator so that runs are reproducible.
//
// Coordinates are translated to the bounding box's lower-left corner first
// (and the rectangle back): on raw coordinates of about 1e8 to 1e9 the
// library's intersection tests fail and almost every rectangle sticks out
// of the polygon. The configuration "lr-ap-raw" shows this.

import { readFileSync, writeFileSync } from "node:fs";
import { pathToFileURL } from "node:url";

const [dir, polygonsPath, outPath, aspectArg] = process.argv.slice(2);
const aspect = Number(aspectArg ?? 1);

// mulberry32
let seed = 42;
Math.random = () => {
  seed |= 0;
  seed = (seed + 0x6d2b79f5) | 0;
  let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};

const { largestRect } = await import(pathToFileURL(`${dir}/es/index.js`).href);
const polygons = JSON.parse(readFileSync(polygonsPath, "utf8"));

// Axis-parallel (angle 0) or the default angle set (-90..90 in steps of 5
// degrees); with the default simplification (tolerance 0.02) or without.
const configs = [
  ["lr-ap", { angle: 0, tolerance: 0.02 }],
  ["lr-ap-nosimp", { angle: 0, tolerance: 0 }],
  ["lr-rr", { tolerance: 0.02 }],
  ["lr-rr-nosimp", { tolerance: 0 }],
];
const configsRaw = [["lr-ap-raw", { angle: 0, tolerance: 0 }]];

const rows = ["input,method,seconds,x0,y0,x1,y1,x2,y2,x3,y3"];

function run(name, ring, o, dx, dy, label) {
  seed = 42;
  const t0 = process.hrtime.bigint();
  let r = null;
  try {
    r = largestRect(ring, { ...o, aspectRatio: aspect, cache: false });
  } catch (e) {
    r = null;
  }
  const seconds = Number(process.hrtime.bigint() - t0) / 1e9;
  const corners =
    r && r.points ? r.points.slice(0, 4).flatMap(([x, y]) => [x + dx, y + dy]) : [];
  if (name !== null)
    rows.push([name, label, seconds, ...(corners.length === 8 ? corners : Array(8).fill(""))].join(","));
}

function local(p) {
  const dx = Math.min(...p.outer.map((v) => v[0]));
  const dy = Math.min(...p.outer.map((v) => v[1]));
  return [p.outer.map(([x, y]) => [x - dx, y - dy]), dx, dy];
}

// Warm up the JIT on the first polygon (not recorded).
{
  const [ring, dx, dy] = local(polygons[0]);
  for (const [label, o] of configs) run(null, ring, o, dx, dy, label);
}

for (const p of polygons) {
  const [ring, dx, dy] = local(p);
  for (const [label, o] of configs) run(p.name, ring, o, dx, dy, label);
  for (const [label, o] of configsRaw) run(p.name, p.outer, o, 0, 0, label);
}
writeFileSync(outPath, rows.join("\n") + "\n");
