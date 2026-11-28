"use strict";

// Deterministically remove the baked 8 px checkerboard from the supplied PNG.
// Foreground RGB values are never changed; only an alpha channel is added.

const sharp = require("sharp");

const input = process.argv[2];
const output = process.argv[3];
if (!input || !output) {
  console.error("Usage: node remove_checkerboard_background.cjs input.png output.png");
  process.exit(2);
}

const PERIOD = 16;
const SAMPLE_ROWS = 32;

function median(values) {
  values.sort((a, b) => a - b);
  return values[Math.floor(values.length / 2)];
}

async function main() {
  const { data, info } = await sharp(input)
    .removeAlpha()
    .raw()
    .toBuffer({ resolveWithObject: true });
  const { width, height } = info;

  // Estimate the repeating checkerboard tile from the unobstructed top edge.
  const samples = Array.from({ length: PERIOD * PERIOD }, () => [[], [], []]);
  for (let y = 0; y < Math.min(SAMPLE_ROWS, height); y++) {
    for (let x = 0; x < width; x++) {
      const phase = (y % PERIOD) * PERIOD + (x % PERIOD);
      const i = (y * width + x) * 3;
      samples[phase][0].push(data[i]);
      samples[phase][1].push(data[i + 1]);
      samples[phase][2].push(data[i + 2]);
    }
  }
  const tile = samples.map((channels) => channels.map(median));

  const rgba = Buffer.alloc(width * height * 4);
  const alpha = new Uint8Array(width * height);
  for (let y = 0; y < height; y++) {
    for (let x = 0; x < width; x++) {
      const p = y * width + x;
      const i = p * 3;
      const o = p * 4;
      const r = data[i];
      const g = data[i + 1];
      const b = data[i + 2];
      const bg = tile[(y % PERIOD) * PERIOD + (x % PERIOD)];
      const dr = r - bg[0];
      const dg = g - bg[1];
      const db = b - bg[2];
      const distance = Math.sqrt(dr * dr + dg * dg + db * db);
      const chroma = Math.max(r, g, b) - Math.min(r, g, b);

      // Feather around the learned background colors. Saturated pixels are
      // unambiguously foreground and remain fully opaque.
      let a = Math.round(255 * Math.max(0, Math.min(1, (distance - 26) / 44)));
      if (chroma >= 12) a = Math.max(a, Math.round(255 * Math.min(1, (chroma - 7) / 16)));

      rgba[o] = r;
      rgba[o + 1] = g;
      rgba[o + 2] = b;
      rgba[o + 3] = a;
      alpha[p] = a;
    }
  }

  // Preserve neutral fills enclosed by colored/dark outlines (white paper,
  // gray nodes, clothing, skin, etc.) by filling background-like holes that
  // are not connected to the canvas edge.
  const exterior = new Uint8Array(width * height);
  const queue = new Int32Array(width * height);
  let head = 0;
  let tail = 0;
  function seed(p) {
    if (!exterior[p] && alpha[p] < 96) {
      exterior[p] = 1;
      queue[tail++] = p;
    }
  }
  for (let x = 0; x < width; x++) {
    seed(x);
    seed((height - 1) * width + x);
  }
  for (let y = 0; y < height; y++) {
    seed(y * width);
    seed(y * width + width - 1);
  }
  while (head < tail) {
    const p = queue[head++];
    const x = p % width;
    const y = Math.floor(p / width);
    if (x > 0) seed(p - 1);
    if (x + 1 < width) seed(p + 1);
    if (y > 0) seed(p - width);
    if (y + 1 < height) seed(p + width);
  }
  for (let p = 0; p < alpha.length; p++) {
    // The supplied checkerboard has small local intensity variation, so we
    // intentionally keep the learned per-pixel alpha instead of globally
    // filling enclosed regions (which could mistake checker cells for holes).
    if (alpha[p] < 96 && !exterior[p] && false) rgba[p * 4 + 3] = 255;
  }

  await sharp(rgba, { raw: { width, height, channels: 4 } })
    .png()
    .toFile(output);
  console.log(output);
}

main().catch((error) => {
  console.error(error);
  process.exit(1);
});
