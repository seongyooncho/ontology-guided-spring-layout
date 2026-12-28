const fs=require('fs'),model=require('./model.cjs'),D=require('./historical.json')
const list=fs.readFileSync('go2006.csv','utf8').trim().split(/\r?\n/).slice(1).map(l=>l.split(','))
const ok=new Set(list.filter(r=>r[2]!='IPI').map(r=>r[0]+r[1].slice(3)))
const noIPI={...D,p:D.p.map(([n,id,...t])=>[n,id,...t.filter(k=>ok.has(n+k))])}
let seed=20061227
function rand(){return (seed=Math.imul(seed,1664525)+1013904223>>>0)/4294967296}
let tasks=Array.from({length:4},()=>[]),count=0
const files=tasks.map((t,i)=>fs.openSync('jobs'+i,'w'))
function emit(mode,m,steps,comp=false){
 let f=count++%4,idx=new Map(m.nodes.map((n,i)=>[n,i]))
 tasks[f].push([mode,m.ps.map(p=>p.n),m.ppi.map(([a,b])=>[a.n,b.n]),m.go.length])
 fs.writeSync(files[f],[[m.nodes.length,m.ps.length,m.ppi.length,m.links.length,steps,+comp],...m.nodes.map(n=>[n.x,n.y,n.z,n.r||0]),...m.ppi.concat(m.links).map(([a,b])=>[idx.get(a),idx.get(b)])].map(r=>r.join(' ')).join('\n')+'\n')
}
for(let i=0;i<32;i++){
 let s=rand()*4294967296>>>0
 for(let mode of ['Mobile','PPI','Ontology','NoIPI'])emit(mode,model(mode==='NoIPI'?noIPI:D,mode==='Ontology'?[]:D.e,mode!=='PPI',null,s),600)
}
for(let i=0;i<4000;i++){
 let e,sub
 do{e=[D.e[Math.floor(rand()*D.e.length)],D.e[Math.floor(rand()*D.e.length)]]
 sub=new Set(e.flatMap(r=>r.slice(0,2)))}while(sub.size!=4)
 let s=rand()*4294967296>>>0
 let m=model(D,e,true,sub,s)
 emit('Local',m,600)
 emit('Component',m,600,true)
 emit('LocalPPI',model(D,e,false,sub,s),600)
}
tasks.forEach((t,i)=>{fs.closeSync(files[i]);fs.writeFileSync('meta'+i+'.json',JSON.stringify(t))})
