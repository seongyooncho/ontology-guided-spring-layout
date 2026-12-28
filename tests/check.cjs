const fs=require('fs'),vm=require('node:vm'),assert=require('node:assert/strict'),html=fs.readFileSync('Ontology-Guided-Spring-Layout.html','utf8')
const code=html.split('<script>')[1].split('</script>')[0]
const vals={foldNo:'avg',foldBy:'hits',cut:'100',sort:'Mobile',find:''}
const nodes={},calls=[],exportsList=[]
const ctx=new Proxy({},{get:(o,k)=>o[k]||(()=>{})})
const document={body:{dataset:{}},getElementById:k=>nodes[k]??={value:vals[k]??'',contentWindow:{postMessage(m){calls.push(m)}},getContext:()=>ctx},querySelectorAll:()=>[],createElement(){return {click(){exportsList.push(this.download)}}}}
const location={hash:''},window={scrollTo(){},addEventListener(){}}
try{
new Function(code)
eval(code+`
assert(!/[가-힣]/.test(src+html))
assert(!/Mobile GO|MobileGO|GO sensitivity|Temporal test/i.test(html))
assert.equal(document.body.dataset.page,'overview')
assert(q('comparison').innerHTML.includes('50.8'))
assert(q('foldScores').innerHTML.includes('Spring layout (ours)'))
assert.equal(map.nodes.length,1491)
assert.equal(map.edges.length,1051)
preview.onkeydown({key:'ArrowLeft',preventDefault(){}})
for(let t of tabs){
 location.hash='#'+t;route()
 assert.equal(document.body.dataset.page,t)
 assert.equal(tabs.filter(i=>!q(i).hidden).length,1)
 if(t==='explorer')q('screen').onload()
}
for(let m of Object.keys(names)){
 q('sort').value=m;q('find').value='';search()
 assert.equal(found.length,8673)
 assert(!/undefined|NaN|Infinity/.test(q('pairRows').innerHTML+q('pairHead').innerHTML))
 page(Math.floor((found.length-1)/12));openPair(0)
 location.hash='#explorer';route();assert.equal(calls.at(-1)[1],found[0][0])
 q('find').value=data.ids[found[0][0]];search();assert(found.length>0)
}
q('find').value='GGA1 GGA2';search();assert.equal(found.length,1)
q('save').onclick();q('scoreCSV').onclick();assert.equal(exportsList.length,2)
q('find').value='no-match';search();assert(q('save').disabled)
for(let f of ['avg','0','1','2','3','4'])for(let k of ['ap','auc','hits'])for(let n of [20,50,100,500]){
 q('foldNo').value=f;q('foldBy').value=k;q('cut').value=n;renderFold()
 const scoreRows=q('foldScores').innerHTML.split('<tr').slice(1)
 assert.equal(scoreRows.length,11)
 assert.equal(scoreRows.filter(row=>row.includes('<sup>*</sup>')).length,3)
 for(const [method,year] of Object.entries({Mobile:2006,NCN:2024,GAE:2016,GAE_GO:2016,L3N:2023,CN:2003,PPI:1984,LR:2026,Ontology:2026,NoIPI:2026,JaccardGO:2026})){
   const row=scoreRows.find(row=>row.includes('<td>'+names[method]+'</td>'))
   assert(row && row.split('</td>')[1].includes('>'+year+'<'),method)
 }
 assert(!/NaN|undefined|Infinity/.test(q('foldScores').innerHTML+q('cvStat').innerHTML))
}
assert(q('screen').srcdoc===src)
console.log('Five sections, 72 benchmark states, 11 sorts, search, exports, preview, pair navigation passed')
`)
const sc=nodes.screen.srcdoc.split('<script>')[1].split('</script>')[0]
new Function(sc)
const fake=new Proxy({measureText:t=>({width:t.length*7})},{get:(o,k)=>o[k]||(()=>{})})
const els={},context={document:{getElementById(id){return els[id]??={value:1,checked:true,clientWidth:960,clientHeight:730,getContext:()=>fake,style:{},replaceChildren(){},classList:{toggle(){}}}},createElement:()=>({})},window:{addEventListener(){}},requestAnimationFrame:()=>{},devicePixelRatio:1,Option:class{},assert,console}
vm.runInNewContext(sc+`
for(let y of [2006,2021,2026]){
 let d=snapshots[y]
 pickYear(y,d.e[0][0],d.e[0][1]);frame()
 assert.equal($('dataset').value,String(y))
 assert.equal(modelNow.steps,600)
 assert.equal(modelNow.ps.length,140)
 assert.equal(modelNow.go.length,{2006:593,2021:1451,2026:1351}[y])
 assert.equal(modelNow.ppi.length,{2006:592,2021:807,2026:1051}[y])
 assert.equal(modelNow.links.length,{2006:781,2021:1900,2026:2031}[y])
 assert.equal(140-new Set(d.e.flatMap(r=>r.slice(0,2))).size,{2006:25,2021:12,2026:9}[y])
 assert(modelNow.nodes.every(n=>Number.isFinite(n.x+n.y+n.z)))
 assert(modelNow.go.every(n=>Math.abs(Math.hypot(n.x,n.z)-n.r)<1e-7))
 assert(+$('dist').textContent>0)
 $('hide').onclick();assert.equal(modelNow.ppi.length,d.e.length-1)
 $('hide').onclick();assert.equal(modelNow.ppi.length,d.e.length)
 $('base').onclick();frame();assert.equal(modelNow.go.length,0)
 $('go').onclick();frame()
 console.log(y,'3D scene and controls checked in mock DOM')
}
`,context)
}catch(e){console.log(e.message,String(e.stack).split('\n').filter(t=>t.length<230).slice(-12));process.exitCode=1}
