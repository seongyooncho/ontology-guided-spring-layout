const fs=require('fs'),vm=require('node:vm'),assert=require('node:assert/strict'),html=fs.readFileSync('Ontology-Guided-Spring-Layout.html','utf8')
const code=html.split('<script id="study-js">')[1].split('</script>')[0]
const chapterIds=[...html.matchAll(/<section id="([^"]+)" class="chapter[^"]*"/g)].map(x=>x[1])
assert.deepEqual(chapterIds,['overview','model','reproduction','results','comparison','reflection'])
assert(!/role="tab|class="tabs"|href="species.html"/i.test(html))
assert.equal((html.match(/<h1\b/g)||[]).length,1)
for(const phrase of ['Astra','UIS','2006','0.131','0.320','0.254','0.508','59.0%','50.1%','9.7%','19,507 nodes','5,690 nodes','1,271 nodes','demo-weight','id="sp-comparison"'])assert(html.includes(phrase),phrase)
const markup=html.replace(/<script[^>]*>[\s\S]*?<\/script>/g,'')
const layoutIds=[...markup.matchAll(/\sid="([^"]+)"/g)].map(m=>m[1])
assert.equal(new Set(layoutIds).size,layoutIds.length,'Duplicate HTML IDs')
for(const [,key] of markup.matchAll(/\shref="#([^"]+)"/g))assert(layoutIds.includes(key),'Missing #'+key)
const vals={split:'balanced',foldNo:'avg',foldBy:'hits',cut:'100',sort:'Mobile',find:''}
const nodes={},calls=[],exportsList=[]
const ctx=new Proxy({},{get:(o,k)=>o[k]||(()=>{})})
const document={body:{dataset:{}},getElementById:k=>{assert(layoutIds.includes(k),'No HTML element #'+k);return nodes[k]??={value:vals[k]??'',contentWindow:{postMessage(m){calls.push(m)}},getContext:()=>ctx}},querySelectorAll:()=>[],createElement(){return {click(){exportsList.push(this.download)}}}}
const location={hash:''},window={scrollTo(){},addEventListener(){},history:{replaceState(a,b,hash){location.hash=hash}}}
try{
new Function(code)
eval(code+`
assert(!/[가-힣]/.test(src+html))
assert(!/Mobile GO|MobileGO|GO sensitivity|Temporal test/i.test(html))
assert(!loaded)
assert(html.includes('<option value="balanced" selected>Equal weight per paper</option>'))
assert(html.includes('href="#benchmark-papers"'))
location.hash='#benchmark';route()
assert.equal(q('split').value,'balanced')
assert(!q('balancedView').hidden&&q('foldView').hidden)
assert.equal(q('overviewScore').textContent,(100*balanced.models.Mobile.matched).toFixed(1)+'%')
assert.equal(q('matchedScore').textContent,q('overviewScore').textContent)
assert.equal(q('matchedRows').innerHTML.split('<tr').length,12)
assert(q('degreeControl').innerHTML.includes('Degree control')&&!q('degreeControl').innerHTML.includes('href=')&&!q('degreeControl').innerHTML.includes('ref-year'))
assert.equal(q('repeatScores').innerHTML.split('<tr').length,13)
assert.equal(q('pairedRows').innerHTML.split('<tr').length,5)
assert.equal(q('balancedWeights').innerHTML.split('<tr').length,4)
assert.equal(balanced.weights.length,3)
assert(balanced.weights.every(w=>w.length===5))
const [balancedHeader,...balancedRows]=exportBalanced()
assert.equal(balancedRows.length,12)
let previousScore=1
for(const row of balancedRows){
 assert.equal(row.length,balancedHeader.length)
 const key=Object.keys(balanced.models).find(m=>modelLabel(m)===row[0])
 const v=balanced.models[key]
 assert.equal(row[1],v.matched)
 assert.deepEqual(row.slice(6,9),v.seeds)
 assert.equal(v.seeds.length,3)
 assert.equal(row[9],balanced.deltas[key]?.diff??'')
 if(key==='Degree')continue
 assert(v.matched<=previousScore)
 previousScore=v.matched
 const scoreRow=q('matchedRows').innerHTML.split('<tr').find(r=>r.includes(methodLink(key)))
 assert(scoreRow.includes(methodYear(key))&&scoreRow.includes(pct(v.matched))&&scoreRow.includes(interval(v)))
}
for(const k of ['matchedRows','degreeControl','pairedRows','repeatScores','balancedWeights','balancedPreview']){
 assert(!/NaN|undefined|Infinity/.test(q(k).innerHTML))
}
q('balancedCSV').onclick()
assert.equal(exportsList.pop(),'partner-ranking.csv')
location.hash='#benchmark-papers';route()
assert(q('balancedView').hidden&&!q('foldView').hidden)
assert.equal(q('split').value,'papers')
const meanOfFolds=id=>cv.byfold[id].reduce((sum,row)=>sum+row.k100,0)/5
const meanOurs=meanOfFolds('Mobile')
assert.equal(q('meanHits').textContent,meanOurs.toFixed(1))
assert.equal(q('ncnRatio').textContent,(100*meanOurs/meanOfFolds('NCN')).toFixed(1)+'%')
assert(q('panelComparison').innerHTML.includes('<strong>'+meanOurs.toFixed(1)+'</strong>'))
assert.equal(cv.selected.length,5)
assert.equal(currentStudy(),paperCV)
assert.equal(paperCV.selected.length,5)
assert(q('paperPooled').textContent.includes('46 of 391 (11.8%)'))
assert(q('paperPooled').textContent.includes('76 of 391 (19.4%)'))
assert(html.includes('NCN recovered 50 and our layout recovered 18')&&html.includes('NCN recovered 26 and our layout recovered 28'))
assert(html.includes('37968396')&&html.includes('66 targets had at least 20 shared partners'))
assert.deepEqual(paperCV.meta.map(m=>m.hidden),[26,26,51,70,218])
assert.equal(paperCV.meta.reduce((s,m)=>s+m.papers,0),497)
paperCV.meta.forEach((m,j)=>{
 assert.equal(m.hidden+m.train,1051)
 assert.equal(m.removed+m.annotations,2031)
 assert.equal(m.hidden,paperCV.byfold.Mobile[j].h)
 assert.equal(8679+m.hidden,paperCV.byfold.Mobile[j].n)
})
assert(html.includes('href="#benchmark-links"'))
assert(q('paperProfile').hidden===false&&q('linkDiagnostics').hidden)
location.hash='#benchmark-links';route()
assert.equal(currentStudy(),cv)
assert(q('benchmark').open)
assert(q('paperProfile').hidden&&!q('linkDiagnostics').hidden)

assert(html.includes('304</td>')&&html.includes('94.70%')&&html.includes('295 had a paper'))
assert(html.includes('RPN1 and RPN10')&&html.includes('31 shared partners'))
assert.equal(Object.keys(paperLinks).length,8)
assert.equal(new Set(Object.values(paperLinks)).size,7)
assert.equal(paperLinks.GAE,paperLinks.GAE_GO)
for(const id of ['NoIPI','Ontology','JaccardGO']){
 let opened=false
 q('ref-'+id).innerHTML=id
 q('controlNote').showModal=()=>{opened=true}
 explainControl(id)
 assert(opened && q('controlText').innerHTML===id)
}
assert(cv.selected.every(pct=>sweep.some(row=>row.ppi_pct===100&&row.go_pct===pct)))
assert(html.includes('§4.4')&&html.includes('four inner folds'))
assert(q('foldScores').innerHTML.includes('Spring layout (ours)'))
assert.equal(q('retention').value,'100')
const levelsToTest=[...new Set(sweep.map(r=>r.ppi_pct))]
assert(levelsToTest.length>1)
assert.equal(q('retention').innerHTML.split('<option').length-1,levelsToTest.length)
const mainScores=q('foldScores').innerHTML
for(const pct of levelsToTest){
 const tested=sweep.filter(r=>r.ppi_pct===pct).sort((a,b)=>a.go_pct-b.go_pct)
 assert(tested.some(r=>r.go_pct===0)&&tested.some(r=>r.go_pct===100))
 assert.equal(new Set(tested.map(r=>r.go_pct)).size,tested.length)
 assert.equal(new Set(tested.map(r=>r.links)).size,1)
 assert(q('retention').innerHTML.includes('value="'+pct+'">'+pct+'% · '+tested[0].links.toFixed(1)+' links per fold'))
 q('retention').value=String(pct)
 q('retention').onchange()
 const best=Math.max(...tested.map(r=>r.k100))
 const rowsShown=q('sweepRows').innerHTML.split('<tr').slice(1)
 assert.equal(rowsShown.length,tested.length)
 assert(q('sweepSummary').textContent.includes(best.toFixed(1)+' hits'))
 tested.forEach((r,i)=>{
  const row=rowsShown[i]
  assert.equal(row.includes('class="hl"'),r.k100===best)
  assert(row.includes('<td>'+r.go_pct+'%</td>'))
  assert(row.includes('width:'+r.k100+'%'))
  assert(row.includes('<span>'+r.k100.toFixed(1)+'</span>'))
  assert(row.includes('<td>'+r.ap.toFixed(3)+'</td><td>'+r.auc.toFixed(3)+'</td>'))
 })
 assert.equal(q('foldScores').innerHTML,mainScores)
}
console.log('Checked',sweep.length,'GO weights and training fractions')
assert.equal(map.nodes.length,1491)
assert.equal(map.edges.length,1051)
preview.onkeydown({key:'ArrowLeft',preventDefault(){}})
for(let t of chapterIds){
 location.hash='#'+t;route()
 for(const id of chapterIds)assert(!q(id).hidden)
}
assert(!loaded)
location.hash='#explorer';route()
assert(loaded&&q('explorer').open)
q('screen').onload()
q('explorer').open=false;q('explorer').ontoggle()
assert.equal(calls.at(-1)[0],'stop')
location.hash='#pairs';route()
assert(q('pairs').open)
for(let m of Object.keys(names)){
 q('sort').value=m;q('find').value='';search()
 assert.equal(found.length,8673)
 assert(!/undefined|NaN|Infinity/.test(q('pairRows').innerHTML+q('pairHead').innerHTML))
 page(Math.floor((found.length-1)/12));openPair(0)
 if(!calls.at(-1).includes(found[0][0]))route();assert.equal(calls.at(-1)[1],found[0][0]);location.hash='#pairs';route()
 q('find').value=data.ids[found[0][0]];search();assert(found.length>0)
}
q('find').value='GGA1 GGA2';search();assert.equal(found.length,1)
q('save').onclick();q('scoreCSV').onclick();assert.equal(exportsList.length,2)
q('find').value='no-match';search();assert(q('save').disabled)
for(let split of ['papers','links']){
 const study=split==='papers'?paperCV:cv
 q('split').value=split;q('split').onchange()
 assert.equal(location.hash,split==='papers'?'#benchmark-papers':'#benchmark-links')
 assert.equal(currentStudy(),study)
 assert.equal(q('paperProfile').hidden,split==='links')
 assert.equal(q('linkDiagnostics').hidden,split==='papers')
 q('scoreCSV').onclick()
 assert.equal(exportsList.at(-1),split==='papers'?'paper-holdout.csv':'link-recovery.csv')
 const [header,...exportRows]=exportFolds()
 assert.equal(exportRows.length,55)
 for(const row of exportRows){
  assert.equal(row.length,header.length)
  const id=Object.keys(names).find(m=>names[m]===row[1]),j=row[0]-1
  const stats=study.byfold[id][j]
  assert.equal(row[header.indexOf('split')],split)
  assert.equal(row[header.indexOf('hidden')],stats.h)
  assert.equal(row[header.indexOf('recall100')],stats.k100/stats.h)
  assert.equal(row[header.indexOf('selected_go_pct')],id==='Mobile'?study.selected[j]:'')
  assert.equal(row[header.indexOf('go_links_removed')],split==='papers'?study.meta[j].removed:0)
 }
for(let f of ['avg','0','1','2','3','4'])for(let k of ['ap','auc','hits','recall'])for(let n of [20,50,100,500]){
 q('foldNo').value=f;q('foldBy').value=k;q('cut').value=n;renderFold()
 const shownWeights=q('foldWeights').innerHTML.split('<li').slice(1)
 assert.equal(shownWeights.length,5)
 study.selected.forEach((pct,i)=>{
  const item=shownWeights[i]
  assert(item.includes('Fold '+(i+1)+'</span><strong>'+pct+'%</strong>'))
  assert.equal(item.includes('PPI only'),pct===0)
  assert.equal(item.includes('aria-current="true"'),f===String(i))
 })
 const scoreRows=q('foldScores').innerHTML.split('<tr').slice(1)
 assert.equal(scoreRows.length,11)
 const scored=f==='avg'?study.stats.Mobile:study.byfold.Mobile[+f]
 const assessed=f==='avg'?study.byfold.Mobile:[scored]
 const exp=assessed.reduce((s,v)=>s+v.h*n/v.n,0)/assessed.length
 assert(q('cvStat').innerHTML.includes(exp.toFixed(2)))
 assert.equal(q('splitScores').innerHTML.split('<tr').length,12)
 assert(!/NaN|undefined|Infinity/.test(q('splitScores').innerHTML))
 if(split==='papers'){
  assert.equal(q('paperRows').innerHTML.split('<tr').length,6)
  assert.equal(q('paperRows').innerHTML.includes('class="hl"'),f!=='avg')
  assert(!/NaN|undefined|Infinity/.test(q('paperRows').innerHTML))
 }
 const oursRow=scoreRows.find(row=>row.includes('<td>'+methodLink('Mobile')+'</td>'))
 assert(oursRow.includes('<td>'+scored['k'+n].toFixed(1)+(f==='avg'?' ± ':'</td>')))
 assert.equal(scoreRows.filter(row=>row.includes('<sup>*</sup>')).length,3)
 for(const [method,year] of Object.entries({Mobile:2006,NCN:2024,GAE:2016,GAE_GO:2016,L3N:2023,CN:2003,PPI:1984,LR:2026,Ontology:2026,NoIPI:2026,JaccardGO:2026})){
   const row=scoreRows.find(row=>row.includes('<td>'+methodLink(method)+'</td>'))
   assert(row && row.split('</td>')[1].includes('>'+year+'<'),method)
     const assessedRows=f==='avg'?study.byfold[method]:[study.byfold[method][+f]]
     const expectedRecall=assessedRows.reduce((s,v)=>s+100*v['k'+n]/v.h,0)/assessedRows.length
     assert(row.includes('<td>'+expectedRecall.toFixed(1)+(f==='avg'?' ± ':'</td>')))
     if(methods[method].control){
       assert(row.includes('aria-haspopup="dialog"')&&html.includes('id="ref-'+method+'"'))
     }else{
       assert(row.includes('href="'+paperLinks[method]+'"')&&paperLinks[method].startsWith('https://')&&row.includes('target="_blank"'))
       assert(html.split('<script id="study-js">')[0].includes('href="'+paperLinks[method]+'"'))
     }
 }
 assert(!/NaN|undefined|Infinity/.test(q('foldScores').innerHTML+q('cvStat').innerHTML))
}
}
assert(q('screen').srcdoc===src)
q('split').value='balanced';q('split').onchange()
assert.equal(location.hash,'#benchmark')
assert(!q('balancedView').hidden&&q('foldView').hidden)
console.log('Six continuous sections, 12 partner scores, 192 benchmark states and both splits, 11 sorts, search, exports, preview, pair navigation passed')
`)
const sc=nodes.screen.srcdoc.split('<script>')[1].split('</script>')[0]
new Function(sc)
const fake=new Proxy({measureText:t=>({width:t.length*7})},{get:(o,k)=>o[k]||(()=>{})})
const els={},context={document:{getElementById(id){return els[id]??={value:1,checked:true,setAttribute(k,v){this[k]=v},clientWidth:960,clientHeight:730,getContext:()=>fake,style:{},replaceChildren(){},classList:{toggle(){}}}},createElement:()=>({})},window:{addEventListener(){}},requestAnimationFrame:()=>{},devicePixelRatio:1,Option:class{},assert,console}
vm.runInNewContext(sc+`
for(let y of [2006,2021,2026]){
 let d=snapshots[y]
 pickYear(y,d.e[0][0],d.e[0][1]);frame()
 assert.equal($('dataset').value,String(y))
 assert.equal(modelNow.steps,600)
 assert.equal(modelNow.ps.length,140)
 assert.equal($('val').textContent,Number((100*d.weight).toFixed(1))+'%')
 assert.equal(modelNow.go.length,d.weight?{2006:593,2021:1451,2026:1351}[y]:0)
 assert.equal(modelNow.ppi.length,{2006:592,2021:807,2026:1051}[y])
 assert.equal(modelNow.links.length,d.weight?{2006:781,2021:1900,2026:2031}[y]:0)
 assert.equal(140-new Set(d.e.flatMap(r=>r.slice(0,2))).size,{2006:25,2021:12,2026:9}[y])
 assert(modelNow.nodes.every(n=>Number.isFinite(n.x+n.y+n.z)))
 assert(modelNow.go.every(n=>Math.abs(Math.hypot(n.x,n.z)-n.r)<1e-7))
 assert(+$('dist').textContent>0)
 $('hide').onclick();assert.equal(modelNow.ppi.length,d.e.length-1)
 $('hide').onclick();assert.equal(modelNow.ppi.length,d.e.length)
 $('base').onclick();frame();assert.equal(modelNow.go.length,0)
 $('go').onclick();frame()
 $('goLight').onclick()
 assert.equal($('val').textContent,'10%')
 assert($('coefficient').textContent.includes('0.0067'))
 assert.equal(modelNow.links.length,{2006:781,2021:1900,2026:2031}[y])
 $('goFull').onclick()
 assert.equal($('val').textContent,'100%')
 console.log(y,'3D scene and controls checked in mock DOM')
}
`,context)
}catch(e){console.log(e.message,String(e.stack).split('\n').filter(t=>t.length<230).slice(-12));process.exitCode=1}
