// Geometry control only. The seven 2012 pairs were already in the 2006 association archive.
const fs=require('fs'),model=require('./model.cjs'),D=require('./historical.json')
const names=s=>s.replaceAll('N','RPN').replaceAll('T','RPT').split(' ')
const panel=names('T1 T2 T3 T4 T5 T6 N1 N2 N10 N3 N5 N6 N7 N8 N9 N11 N12')
const data={p:panel.map((n,i)=>[n,n,i<9?'base':'lid',...i<6?['ATPase']:i==8?['Ub']:[]]),terms:[['RP','19S','C'],['base','base','C','RP'],['lid','lid','C','RP'],['MF','function','F'],['ATPase','ATPase','F','MF'],['Ub','polyubiquitin binding','F','MF']]}
const key=(a,b)=>[a,b].sort().join('-'),pairs=s=>names(s).map(t=>key(...t.split('-')))
const edges=pairs('T3-T5 T3-T6 T4-T5 N3-N7 N3-N12 N5-N6 N5-N8 N5-N9 N5-N11 N8-N9 N8-N11 N9-N11 N9-T3 N3-N5 N9-N10 N12-N10')
const e=edges.map(k=>k.split('-'))
let lines=[],meta=[]
for(let [i,a] of e.entries())for(let b of e.slice(i+1)){
 let sub=new Set([...a,...b]);if(sub.size<4)continue
 let ks=a.flatMap(x=>b.map(y=>key(x,y))).filter(k=>!edges.includes(k))
 meta.push({a,b,sub,ks})
}
for(let mode of ['Manual','Archive'])for(let s=1;s<=100;s++)for(let [j,{a,b,sub,ks}] of meta.entries()){
 let m=model(mode==='Manual'?data:{p:panel.map(n=>D.p.find(t=>t[0]===n)),terms:D.terms},[a,b],true,sub,Math.imul(s*1000+j,2654435761)>>>0)
 let idx=new Map(m.nodes.map((n,i)=>[n,i]))
 fs.writeSync(1,[[m.nodes.length,4,2,m.links.length,600,0],...m.nodes.map(n=>[n.x,n.y,n.z,n.r||0]),...m.ppi.concat(m.links).map(([a,b])=>[idx.get(a),idx.get(b)])].map(r=>r.join(' ')).join('\n')+'\n')
 lines.push([mode,m.ps.map(p=>p.n),ks])
}
fs.writeFileSync('diagmeta.json',JSON.stringify(lines))
