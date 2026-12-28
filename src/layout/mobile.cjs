'use strict';

// Generate reproducible batches of the four spring-layout variants.
const fs = require('node:fs');
const model = require('./model.cjs');
const year = process.argv[2];
const cross = year === '0621' || year === '2106';
const fold = year.startsWith('f');
const go = cross ? '20' + year.slice(2) : year;
const read = name => JSON.parse(fs.readFileSync(name + '.json', 'utf8'));
const graph = read(go);
if (cross) graph.e = read('20' + year.slice(0, 2)).e;

// Retain a term if it has at least one piece of non-IPI evidence.
// Only the first three fields of the extracted CSV are used.
const evidence = fs.readFileSync('go' + (fold ? '2026' : go) + '.csv', 'utf8');
const supported = new Set();
for (const row of evidence.trim().split(/\r?\n/).slice(1)) {
  const [symbol, id, code] = row.split(',', 3);
  if (code !== 'IPI') supported.add(symbol + id.slice(3));
}
const noIPI = {
  ...graph,
  p: graph.p.map(([n, id, ...ts]) => [n, id, ...ts.filter(k => supported.has(n + k))])
};

const prefix = 'temp' + year;
const tasks = Array.from({length: 4}, () => []);
const files = tasks.map((_, i) => fs.openSync(prefix + 'jobs' + i, 'w'));
const modes = cross ? ['Mobile'] : ['Mobile', 'PPI', 'Ontology', 'NoIPI'];
let seed = 20061227;
let count = 0;
try {
  for (let i = 0; i < (fold ? 8 : 32); ++i) {
    seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
    for (const mode of modes) {
      const data = mode === 'NoIPI' ? noIPI : graph;
      const edges = mode === 'Ontology' ? [] : graph.e;
      const m = model(data, edges, mode !== 'PPI', null, seed);
      // The worker assignment controls reduction order downstream.
      const f = (count++ + (cross ? 0 : i)) % files.length;
      tasks[f].push([mode, i, m.ps.map(p => p.n)]);
      fs.writeSync(files[f], model.serialize(m));
    }
  }
} finally {
  for (const file of files) fs.closeSync(file);
}
tasks.forEach((t, i) => fs.writeFileSync(prefix + 'meta' + i + '.json', JSON.stringify(t)));
