#!/usr/bin/env node
// Renders the plots of every generated model in examples/ with R and writes:
//   public/gallery/<id>-<n>.png   the plots exactly as the .R file draws them
//   src/data/gallery.json         plot files, the numeric values R used and the R/deSolve versions
// Run `npm run examples` first if the library changed. Needs Rscript with deSolve installed.
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';

const root = path.join(path.dirname(fileURLToPath(import.meta.url)), '..');
const examples = path.join(root, 'examples');
const pngDir = path.join(root, 'public', 'gallery');
const dataFile = path.join(root, 'src', 'data', 'gallery.json');
const tsv = path.join(fs.mkdtempSync(path.join(os.tmpdir(), 'gallery-')), 'values.tsv');

const r = spawnSync('Rscript', [path.join(root, 'cli', 'render-gallery.R'), examples, pngDir, tsv], { stdio: 'inherit' });
if (r.error || r.status !== 0) {
  console.error(r.error ? `Could not run Rscript: ${r.error.message}` : 'Rendering failed');
  process.exit(1);
}

const gallery = { R: '', deSolve: '', models: {} };
for (const line of fs.readFileSync(tsv, 'utf8').split(/\r?\n/).filter(Boolean)) {
  const [id, kind, name, value] = line.split('\t');
  if (id === '_') { gallery[name] = value; continue; }
  const m = (gallery.models[id] ??= { plots: [], hmax: null, param: {}, init: {}, times: {} });
  m[kind][name] = Number(value);
}

const pngs = fs.readdirSync(pngDir).filter((f) => f.endsWith('.png'));
for (const [id, m] of Object.entries(gallery.models)) {
  m.plots = pngs
    .filter((f) => new RegExp(`^${id}-\\d+\\.png$`).test(f))
    .sort((a, b) => parseInt(a.slice(id.length + 1)) - parseInt(b.slice(id.length + 1)));
  const hmax = fs.readFileSync(path.join(examples, id + '.R'), 'utf8').match(/^out <- ode\(.*hmax = ([^,)]+)/m);
  m.hmax = hmax ? hmax[1] : null;
}
// Stable key order so the file only changes when the results do.
gallery.models = Object.fromEntries(Object.entries(gallery.models).sort(([a], [b]) => a.localeCompare(b)));
fs.writeFileSync(dataFile, JSON.stringify(gallery, null, 2) + '\n');
console.log(`${Object.keys(gallery.models).length} models, ${pngs.length} plots -> public/gallery/, src/data/gallery.json`);
