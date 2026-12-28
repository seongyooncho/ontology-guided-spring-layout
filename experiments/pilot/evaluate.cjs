'use strict';

const fs = require('node:fs');
const path = require('node:path');
const output = path.resolve(__dirname, '../../build/pilot');
const jobs = JSON.parse(fs.readFileSync(path.join(output, 'scores.json'), 'utf8'));
const pairs = s => s.split(' ').map(k => k.split('-').sort().join('-'));

// "Novel" describes the cross-link paper's labels, not first-ever associations.
const novel = pairs('Rpn3-Rpn8 Rpn6-Rpn7 Rpn6-Rpn11 Rpn7-Rpn11 Rpt1-Rpt6 Rpn8-Rpn10 Rpn10-Rpn11');
const other = pairs('Rpn3-Rpn7 Rpn3-Rpn12 Rpn5-Rpn6 Rpn5-Rpn9 Rpn8-Rpn9 Rpn8-Rpn11 Rpn2-Rpt2 Rpn2-Rpt6 Rpt1-Rpt2 Rpt1-Rpt5 Rpt2-Rpt6 Rpt3-Rpt6 Rpt4-Rpt5 Rpn9-Rpt5');
const group = k => k.split('-').map(n => /^Rpn(3|5|6|7|8|9|11|12)$/.test(n) ? 'lid' : 'base').sort().join('_');
const summary = [['model','target','N','targets','hits10','hits20','random20','group_random20',
  'rankAUC','within_group_AUC','seed_AUC_p05','seed_AUC_p95']];
const ranks = [['model','pair','distance_or_cost','midrank','group','novel2012','table2012']];

for (const {label,keys,values,scores} of jobs) {
  const ids = keys.map((_,i) => i);
  const groups = keys.map(group);
  const less = scores.map(s => scores.filter(x => x < s).length);
  const equal = scores.map(s => scores.filter(x => x === s).length);
  // Share the available shortlist positions equally among tied candidates.
  const credit = (i,k) => Math.max(0,Math.min(1,(k-less[i])/equal[i]));
  for (const target of ['novel','table']) {
    const pos = keys.map(k => novel.includes(k) || (target === 'table' && other.includes(k)));
    const yes = ids.filter(i => pos[i]);
    const no = ids.filter(i => !pos[i]);
    function auc(s, within = false) {
      let wins = 0, total = 0;
      for (const i of yes) {
        for (const j of no) {
          if (within && groups[i] !== groups[j]) continue;
          total++;
          wins += s[i] < s[j] ? 1 : s[i] === s[j] ? 0.5 : 0;
        }
      }
      return wins / total;
    }
    const hits = k => yes.reduce((t,i) => t+credit(i,k),0);
    const control = yes.reduce((t,i) => {
      const peers = ids.filter(j => groups[i] === groups[j]);
      return t + peers.reduce((u,j) => u+credit(j,20),0) / peers.length;
    },0);
    const dist = values.map(s => auc(s)).sort((a,b) => a-b);
    summary.push([label,target,keys.length,yes.length,hits(10),hits(20),20*yes.length/keys.length,
      control,auc(scores),auc(scores,true),...[.05,.95].map(q => dist[Math.floor(q*dist.length)])]);
    if (target === 'novel') {
      for (const i of ids.slice().sort((a,b) => scores[a]-scores[b])) {
        ranks.push([label,keys[i],scores[i],less[i]+(equal[i]+1)/2,groups[i],
          +pos[i],+(pos[i] || other.includes(keys[i]))]);
      }
    }
  }
}

for (const [file,rows] of [['summary.csv',summary],['ranks.csv',ranks]]) {
  fs.writeFileSync(path.join(output,file), rows.map(r => r.join(',')).join('\n')+'\n');
}
