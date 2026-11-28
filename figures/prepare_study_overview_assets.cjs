"use strict";

// Convert the image-generated chroma-key sheet into transparent, cropped PNG
// assets for the manuscript study-overview figure.

const fs = require("fs");
const path = require("path");
const sharp = require("sharp");

const repo = path.resolve(__dirname, "..");
const input = path.join(repo, "output", "study_overview_illustrations_chromakey.png");
const outdir = path.join(repo, "output", "study_overview_assets");

const crops = {
  brain: { left: 20, top: 25, width: 500, height: 470 },
  dna: { left: 535, top: 20, width: 440, height: 505 },
  network: { left: 1025, top: 25, width: 500, height: 475 },
  statistics: { left: 15, top: 535, width: 500, height: 455 },
  cohort: { left: 500, top: 525, width: 555, height: 470 },
  bmi: { left: 1080, top: 505, width: 450, height: 500 },
};

function removeGreen(rgba) {
  for (let i = 0; i < rgba.length; i += 4) {
    const r = rgba[i];
    const g = rgba[i + 1];
    const b = rgba[i + 2];
    const dominance = g - Math.max(r, b);

    // The background is a high-saturation green. Use a feathered key to
    // retain anti-aliased illustration edges without a green fringe.
    let alpha = 255;
    if (g > 115 && dominance > 18) {
      alpha = Math.max(0, Math.min(255, Math.round(255 * (1 - (dominance - 18) / 80))));
      if (alpha < 12) alpha = 0;
      if (alpha > 0) rgba[i + 1] = Math.min(g, Math.max(r, b) + 8);
    }
    rgba[i + 3] = alpha;
  }
  return rgba;
}

async function main() {
  fs.mkdirSync(outdir, { recursive: true });
  const { data, info } = await sharp(input)
    .ensureAlpha()
    .raw()
    .toBuffer({ resolveWithObject: true });
  const keyed = removeGreen(data);

  await sharp(keyed, {
    raw: { width: info.width, height: info.height, channels: 4 },
  })
    .png()
    .toFile(path.join(repo, "output", "image1_background_removed.png"));

  for (const [name, crop] of Object.entries(crops)) {
    const cropped = await sharp(keyed, {
      raw: { width: info.width, height: info.height, channels: 4 },
    })
      .extract(crop)
      .png()
      .toBuffer();
    await sharp(cropped)
      .trim({ background: { r: 0, g: 0, b: 0, alpha: 0 }, threshold: 8 })
      .extend({
        top: 12,
        bottom: 12,
        left: 12,
        right: 12,
        background: { r: 0, g: 0, b: 0, alpha: 0 },
      })
      .png()
      .toFile(path.join(outdir, `${name}.png`));
  }
  console.log(outdir);
}

main().catch((error) => {
  console.error(error);
  process.exit(1);
});
