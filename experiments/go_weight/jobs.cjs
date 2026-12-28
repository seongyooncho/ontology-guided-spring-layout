'use strict';

// One seed creates the same initial protein coordinates for every GO weight.
const fs = require('node:fs');
const path = require('node:path');
const model = require('../../src/layout/model.cjs');
const [input, out, count] = process.argv.slice(2);
const graph = JSON.parse(fs.readFileSync(input, 'utf8'));
let seed = 20061227;
for (let i = 0; i < Number(count); ++i) {
  seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
  for (const go of [false, true]) {
    const state = model(graph, graph.e, go, null, seed);
    fs.writeFileSync(path.join(out, (go ? 'go' : 'ppi') + i + '.job'), model.serialize(state));
  }
}
