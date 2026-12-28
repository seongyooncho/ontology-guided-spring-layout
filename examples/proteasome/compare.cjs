'use strict';

// Reproduce the initial 32-protein demonstration with the JavaScript solver.
const model = require('../../src/layout/model.cjs');
const graph = require('./network.json');
const key = (a, b) => JSON.stringify([a, b].sort());
const known = new Set(graph.e.map(([a, b]) => key(a, b)));
const trials = [];
for (const [i, u] of graph.e.entries()) {
  for (const v of graph.e.slice(i + 1)) {
    const proteins = new Set([...u.slice(0, 2), ...v.slice(0, 2)]);
    if (proteins.size === 4) trials.push({u, v, proteins});
  }
}

// The original small demonstration shuffled all disjoint edge pairs.
let seed = 3;
for (let i = trials.length - 1; i > 0; --i) {
  seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
  const j = seed % (i + 1);
  [trials[i], trials[j]] = [trials[j], trials[i]];
}

const rows = ['mode,id,p1,p2,p3,p4,a,b,recorded,distance'];
for (const mode of ['GO', 'PPI']) {
  for (const [i, {u, v, proteins}] of trials.slice(0, 120).entries()) {
    const layout = model(graph, [u, v], mode === 'GO', proteins, 19 + i);
    for (let step = 0; step < 180; ++step) layout.tick(1);
    const diameter = layout.diam();
    for (const a of u.slice(0, 2)) {
      for (const b of v.slice(0, 2)) {
        const p = layout.by.get(a), q = layout.by.get(b);
        const d = Math.hypot(p.x - q.x, p.y - q.y, p.z - q.z) / diameter;
        rows.push([mode, i, ...proteins, a, b, +known.has(key(a, b)), d].join(','));
      }
    }
  }
}
process.stdout.write(rows.join('\n'));
