'use strict';

// Construct the ordered graph and seeded positions shared by both solvers.
// Keep insertion order stable, including the recursive visit to each parent.
function model(d, edges, combined = true, subset = null, seed = 7) {
  function rand() {
    seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
    return seed / 4294967296;
  }

  const ps = d.p.filter(p => !subset || subset.has(p[0]))
    .map(([n, id, ...ts]) => ({n, id, ts, x: rand() - .5, y: rand() - .5, z: rand() - .5}));
  const by = new Map(ps.map(p => [p.n, p]));
  const terms = new Map(d.terms.map(t => [t[0], t]));
  const gs = new Map();
  const levels = [], links = [], tree = [];

  function add(id) {
    if (gs.has(id)) return gs.get(id);
    const [, n, c, ...pa] = terms.get(id);
    const parents = pa.map(add);
    const l = Math.max(0, ...parents.map(g => g.l + 1));
    const g = {n, id, c, l, parents};
    gs.set(id, g);
    (levels[l] ??= []).push(g);
    parents.forEach(p => tree.push([p, g]));
    return g;
  }

  if (combined) {
    for (const p of ps)
      for (const t of p.ts) links.push([p, add(t)]);
  }

  // Greedy adjacent swaps minimize crossings with the preceding layer.
  for (const [l, row] of levels.entries()) {
    function crosses(a, b) {
      let count = 0;
      for (const u of a.parents)
        for (const v of b.parents)
          if (u.l === l - 1 && v.l === l - 1 && u.order > v.order) ++count;
      return count;
    }

    for (let pass = 0; pass < row.length; ++pass) {
      let swapped = false;
      for (let i = 1; i < row.length; ++i) {
        const a = row[i - 1], b = row[i];
        if (crosses(a, b) > crosses(b, a)) {
          row[i - 1] = b;
          row[i] = a;
          swapped = true;
        }
      }
      if (!swapped) break;
    }

    row.forEach((g, i) => {
      g.order = i;
      g.r = .65 * (i + 1 + 1.5) / (row.length + 1.5);
      const a = rand() * Math.PI * 2;
      g.x = g.r * Math.cos(a);
      g.y = l / Math.max(1, levels.length - 1) - .5;
      g.z = g.r * Math.sin(a);
    });
  }

  const go = [...gs.values()], nodes = ps.concat(go);
  const ppi = edges.map(([a, b]) => [by.get(a), by.get(b)]);
  let step = 0;

  function force(a, b, k, rest = 0) {
    const x = b.x - a.x, y = b.y - a.y, z = b.z - a.z;
    const r = Math.max(.0001, Math.hypot(x, y, z));
    const w = (rest ? k * Math.log(r / rest) : -k / (r * r)) / r;
    a.dx += x * w;
    a.dy += y * w;
    a.dz += z * w;
    b.dx -= x * w;
    b.dy -= y * w;
    b.dz -= z * w;
  }

  function tick(power) {
    for (const n of nodes) n.dx = n.dy = n.dz = 0;
    for (const group of [ps, go]) {
      const k = .00054 / Math.sqrt(group.length);
      for (let i = 0; i < group.length; ++i)
        for (let j = 0; j < i; ++j) force(group[i], group[j], k);
    }
    for (const [a, b] of ppi) force(a, b, .09, .19);
    for (const [a, b] of links) force(a, b, .067 * power, .23);
    for (const n of nodes) {
      const norm = Math.hypot(n.dx, n.dy, n.dz);
      const s = Math.min(.32, .035 / Math.max(1e-10, norm)) / (1 + step * .004);
      n.x += s * n.dx;
      n.z += s * n.dz;
      if (n.c) {
        const f = n.r / Math.max(1e-12, Math.hypot(n.x, n.z));
        n.x *= f;
        n.z *= f;
      } else {
        n.y += s * n.dy;
      }
    }
    ++step;
  }

  function diam() {
    let max = 0;
    for (const p of ps)
      for (const q of ps)
        max = Math.max(max, Math.hypot(p.x - q.x, p.y - q.y, p.z - q.z));
    return max || 1;
  }

  return {
    nodes, ps, go, by, tree, links, ppi, tick,
    get steps() { return step; },
    diam
  };
}

// Write one solver.cpp job. Proteins and protein links appear first.
model.serialize = function serialize(m) {
  const idx = new Map(m.nodes.map((n, i) => [n, i]));
  const rows = [
    [m.nodes.length, m.ps.length, m.ppi.length, m.links.length, 600, 0],
    ...m.nodes.map(n => [n.x, n.y, n.z, n.r || 0]),
    ...m.ppi.concat(m.links).map(([a, b]) => [idx.get(a), idx.get(b)])
  ];
  return rows.map(r => r.join(' ')).join('\n') + '\n';
};

module.exports = model;
