'use strict';

// Historical pilot only. The six category nodes below are hand-coded.
const fs = require('node:fs');
const path = require('node:path');
const model = require('../../src/layout/model.cjs');
const output = path.resolve(__dirname, '../../build/pilot');
fs.mkdirSync(output, {recursive: true});

const names = s => s.replaceAll('N', 'Rpn').replaceAll('T', 'Rpt').split(' ');
const panel = names('T1 T2 T3 T4 T5 T6 N1 N2 N10 N3 N5 N6 N7 N8 N9 N11 N12');
const data = {
  p: panel.map((n,i) => [n, n, i < 9 ? 'base' : 'lid', ...(i < 6 ? ['ATPase'] : i === 8 ? ['Ub'] : [])]),
  terms: [
    ['RP','19S','C'], ['base','base','C','RP'], ['lid','lid','C','RP'],
    ['MF','function','F'], ['ATPase','ATPase','F','MF'], ['Ub','polyubiquitin binding','F','MF']
  ]
};
const key = (a,b) => [a,b].sort().join('-');
const edges = fs.readFileSync(path.join(__dirname, 'inputs.csv'), 'utf8')
  .trim().split(/\r?\n/).slice(1).map(row => row.split(',')[0]);
const all = panel.flatMap((a,i) => panel.slice(i+1).map(b => key(a,b)));
const group = n => data.p[panel.indexOf(n)][2];
const stratum = k => k.split('-').map(group).sort().join('_');
const mean = a => a.reduce((x,y) => x+y,0) / a.length;
const len = (a,b) => Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);

function sim(e, keys, mode, seed, sub) {
  let d = data;
  if (mode === 'shuffle') {
    let state = seed, p = data.p.slice();
    for (let i=p.length-1; i>0; i--) {
      state = (Math.imul(22695477,state)+1) >>> 0;
      const j = Math.floor(state/4294967296*(i+1));
      [p[i],p[j]] = [p[j],p[i]];
    }
    d = {...data,p};
    seed = Math.imul(seed,2246822519) >>> 0;
  }
  const m = model(d,mode === 'terms' ? [] : e,mode !== 'ppi',sub,seed);
  for (let i=0; i<600; i++) m.tick(1);
  const diameter = m.diam();
  return keys.map(k => len(...k.split('-').map(n => m.by.get(n))) / diameter);
}

const jobs = [];
function add(label, keys, values) {
  const scores = keys.map((k,i) => mean(values.map(v => v[i])));
  jobs.push({label,keys,values,scores});
}

const modes = ['mobile','ppi','terms','shuffle'];
for (const count of [16,12,17]) {
  const input = edges.slice(0,count);
  const e = input.map(k => k.split('-'));
  const keys = all.filter(k => !input.includes(k));
  const adjacent = (a,b) => input.includes(key(a,b));
  function baseline(ks, suffix = '') {
    add(count+'_group'+suffix,ks,[ks.map(k => +stratum(k).includes('base_lid'))]);
    add(count+'_common'+suffix,ks,[ks.map(k => -panel.filter(n => k.split('-').every(a => adjacent(a,n))).length)]);
  }
  baseline(keys);
  for (const mode of modes) {
    add(count+'_'+mode,keys,Array.from({length:100},(_,i) => sim(e,keys,mode,i+1,null)));
  }
  if (count !== 16) continue;

  // Four-protein contexts use disjoint edges from the main panel only.
  const local = [];
  for (const [i,a] of e.entries()) {
    for (const b of e.slice(i+1)) {
      const sub = new Set([...a,...b]);
      if (sub.size < 4) continue;
      const ks = a.flatMap(x => b.map(y => key(x,y))).filter(k => keys.includes(k));
      local.push({sub,ks,e:[a,b]});
    }
  }
  const ks = keys.filter(k => local.some(l => l.ks.includes(k)));
  console.log('Local contexts',local.length);
  baseline(ks,'_local');
  for (const mode of modes) {
    add(count+'_'+mode+'_local',ks,Array.from({length:100},(_,i) => {
      const r = Object.fromEntries(ks.map(k => [k,[]]));
      for (const [j,l] of local.entries()) {
        const seed = Math.imul((i+1)*1000+j,2654435761) >>> 0;
        sim(l.e,l.ks,mode,seed,l.sub).forEach((s,index) => r[l.ks[index]].push(s));
      }
      return ks.map(k => mean(r[k]));
    }));
  }
}
fs.writeFileSync(path.join(output,'scores.json'), JSON.stringify(jobs));
require('./evaluate.cjs');
