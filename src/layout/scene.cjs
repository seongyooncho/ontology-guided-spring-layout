'use strict';

const fs = require('node:fs');
const model = require('./model.cjs');
const run = require('node:child_process').execFileSync;
const scenes = {};
const seed = (Math.imul(20061227, 1664525) + 1013904223) >>> 0;

for (const year of [2006, 2021, 2026]) {
  const data = require('./' + year + '.json');
  const layout = model(data, data.e, true, null, seed);
  const input = model.serialize(layout);
  const coords = run('./scene', {input, encoding: 'utf8'}).trim().split(/ +/).map(Number);
  if (coords.length !== 3 * layout.nodes.length || !coords.every(Number.isFinite)) {
    throw Error('Invalid scene coordinates for ' + year);
  }

  // Check against the protein-only output of the corresponding first seed.
  const reference = fs.readFileSync('temp' + year + 'positions0', 'utf8')
    .split('\n')[0].trim().split(/ +/).map(Number);
  if (reference.length !== 3 * layout.ps.length ||
      reference.some((v, i) => !Number.isFinite(v) || Math.abs(v - coords[i]) > 1e-6)) {
    throw Error('Scene does not match training for ' + year);
  }
  scenes[year] = coords.map(v => +v.toFixed(9));
}
fs.writeFileSync('scenes.json', JSON.stringify(scenes));
