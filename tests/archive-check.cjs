const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict')
const html=fs.readFileSync('Ontology-Guided-Spring-Layout-Archive.html','utf8')
assert(!/data-id="fold"|id="fold"|2026 recovery|__[A-Z]+__|[가-힣]/.test(html))
assert(html.includes('five-fold cross-validation')&&html.includes('original 100% weight'))
assert(html.includes('Research archive'))
const code=html.split('<script>')[1].split('</script>')[0]
const ids=Array.from(html.split('<script>')[0].matchAll(/\sid="([^"]+)"/g),m=>m[1])
const el={}, defaults={year:'2021',filter:'All',metric:'ap',count:'100',pairYear:'2021',sort:'Mobile',find:''}
const messages=[],archiveWeights={}
for(const id of ids){
 assert(!el[id],id)
 el[id]={value:defaults[id]||'',setAttribute(k,v){this[k]=v},contentWindow:{postMessage(m){messages.push(m)}}}
}
const document={querySelectorAll:()=>[],getElementById:id=>{assert(el[id],id);return el[id]}}
const window={scrollTo(){}}
try{
 new Function(code)
 eval(code+`
 assert.equal(q('late')['aria-pressed'],'true')
 assert(q('metrics').innerHTML.includes('8,875'))
 assert(q('historicalWeights').textContent.includes('39 at the original 100% GO weight'))
 assert(q('historicalWeights').textContent.includes('9 at the original 100% GO weight'))
 assert(q('coldImpact').textContent.includes('scored '+num(data['2006'].report.Cold.Mobile.k100)+' hits'))
 assert(q('studyImpact').textContent.includes('leaves '+data['2021'].report.Without2023.Mobile.h+' reports'))
 assert.equal(swaps.map(r=>r[4]).join(','),'32,8,38,9,17')
 assert.equal(q('swaps').innerHTML.split('<tr').length,6)
 assert.deepEqual(Object.keys(data),['2006','2021'])
 for(let y of Object.keys(data)){
  selectCase(y,'All')
  const button=q(y==='2006'?'early':'late'),weight=data[y].weight,all=data[y].report.All.Mobile
  assert(Number.isFinite(weight)&&weight>=0&&weight<=100)
  archiveWeights[y]=weight
  const label=weight+'% GO'+(weight===0?' (PPI only)':'')
  assert.equal(button['aria-pressed'],'true')
  assert(button.innerHTML.includes(label))
  assert(button.innerHTML.includes(num(all.h)+' later reports among '+num(all.n)+' pairs'))
  assert(button.innerHTML.includes('<strong>'+num(all.k100)+' <small>/ 100</small>'))
  assert(q('historicalWeights').textContent.includes(y+' network scored '+num(all.k100)+' hits in the top 100 at '+label))
  for(let f of ['All','Cold','Connected','TwoPapers','Frozen','Without2023'])for(let m of ['ap','auc','k'])for(let k of [20,50,100,500]){
   q('filter').value=f;q('metric').value=m;q('count').value=String(k);render()
   const report=data[y].report[f],key=m==='k'?'k'+k:m,ours=report.Mobile
   const ranked=Object.values(report),best=Math.max(...ranked.map(r=>r[key]))
   const rank=1+ranked.filter(r=>r[key]>ours[key]).length
   const tied=ranked.filter(r=>r[key]===ours[key]).length>1
   const summary=q('explain').innerHTML
   assert(summary.includes(label))
   assert(summary.includes(rank+' of 11'+(tied?' (tie)':'')+'</span>'))
   assert.equal(summary.includes('Shared rank with'),tied)
   if(weight===0){
    assert.equal(ours[key],report.PPI[key])
    assert(summary.includes(names.PPI))
   }
   assert(q('metrics').innerHTML.includes(num(ours['k'+k])+' <span>/ '+k+'</span>'))
   const scoreRows=q('scores').innerHTML.split('<tr').slice(1)
   assert.equal(scoreRows.length,11)
   assert.equal(scoreRows.filter(row=>row.includes('<sup>*</sup>')).length,3)
   for(const [method,year] of Object.entries({Mobile:2006,NCN:2024,GAE:2016,GAE_GO:2016,L3N:2023,CN:2003,PPI:1984,LR:2026,Ontology:2026,NoIPI:2026,JaccardGO:2026})){
     const row=scoreRows.find(row=>row.includes('<td>'+methodLink(method)+'</td>'))
     assert(row && row.split('</td>')[1].includes('>'+year+'<'),method)
     if(methods[method].control){
       assert(row.includes('aria-haspopup="dialog"')&&html.includes('id="ref-'+method+'"'))
     }else{
       assert(row.includes('href="'+paperLinks[method]+'"')&&paperLinks[method].startsWith('https://')&&row.includes('target="_blank"'))
       assert(html.split('<script>')[0].includes('href="'+paperLinks[method]+'"'))
     }
     if(report[method][key]===best)assert(summary.split('<h3>Leading score</h3>')[1].includes(names[method]))
   }
   for(let id of ['metrics','scores','reason','explain','swaps'])assert(!/undefined|NaN|Infinity/.test(q(id).innerHTML),id)
  }
  for(let m of Object.keys(names)){
   q('sort').value=m;show('pairs',y)
   assert(q('caption').textContent.includes(label))
   assert.equal(found.length,y==='2006'?410:202)
   assert.equal(q('pairHead').innerHTML.split('<th>').length,15)
   for (let i=0;i<Math.ceil(found.length/10);i++){
    page(i)
    assert(!/undefined|NaN|Infinity/.test(q('caption').textContent+q('pairRows').innerHTML+q('pairHead').innerHTML))
   }
   let row=found[0]
   q('find').value=String(row[3]);search();assert(found.includes(row))
   openPair(0)
   if(q('screen').onload)q('screen').onload()
   assert.deepEqual(messages.at(-1),[y,found[0][0],found[0][1]])
   q('find').value='NOMATCH____';search();assert.equal(found.length,0)
  }
 }
 assert.equal(q('screen').srcdoc,src)
 console.log('Archive series verified. 144 temporal views, 22 historical ranking sorts, 5 GO sensitivity rows, search and explorer navigation.')
 `)
 const sc=el.screen.srcdoc.split('<script>')[1].split('</script>')[0]
 new Function(sc)
 const canvas=new Proxy({measureText:t=>({width:t.length*7})},{get:(o,k)=>o[k]||(()=>{})})
 const els={},context={document:{getElementById(id){return els[id]??={value:1,checked:true,setAttribute(k,v){this[k]=v},clientWidth:960,clientHeight:730,getContext:()=>canvas,style:{},replaceChildren(){},classList:{toggle(){}}}},createElement:()=>({})},window:{addEventListener(){}},requestAnimationFrame:()=>{},devicePixelRatio:1,Option:class{},assert,console}
 context.archiveWeights=archiveWeights
 vm.runInNewContext(sc+`
 for(let y of [2006,2021,2026]){
 let d=snapshots[y]
 pickYear(y,d.e[0][0],d.e[0][1]);frame()
 assert.equal($('dataset').value,String(y))
 if(y in archiveWeights)assert.equal(d.weight,archiveWeights[y]/100)
 assert.equal($('val').textContent,Number((100*d.weight).toFixed(1))+'%')
 assert.equal(modelNow.steps,600)
 assert.equal(modelNow.ps.length,140)
 assert.equal(modelNow.go.length,d.weight===0?0:{2006:593,2021:1451,2026:1351}[y])
 assert.equal(modelNow.ppi.length,{2006:592,2021:807,2026:1051}[y])
 assert.equal(modelNow.links.length,d.weight===0?0:{2006:781,2021:1900,2026:2031}[y])
 assert(modelNow.nodes.every(n=>Number.isFinite(n.x+n.y+n.z)))
 assert(modelNow.go.every(n=>Math.abs(Math.hypot(n.x,n.z)-n.r)<1e-7))
 assert(+$('dist').textContent>0)
 }
 console.log('Archive mock DOM checked for all three 3D snapshots.')
 `,context)
}catch(e){console.error(e.message,String(e.stack).split('\n').filter(s=>s.length<210).slice(-10));process.exitCode=1}
