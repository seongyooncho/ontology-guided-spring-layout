// Run with node tests/species.cjs /path/to/rendered-species.html
'use strict'
const assert=require('node:assert/strict')
const fs=require('node:fs')
const vm=require('node:vm')
const html=fs.readFileSync(process.argv[2],'utf8')
const [body,script]=html.split('<script>')
assert(!html.includes('__REPORT__'))
assert(!/Mobile GO|MobileGO|[가-힣]/.test(html))
assert(!/<script[^>]+src=|<link[^>]+stylesheet|@import|\bfetch\(/i.test(html))
const dom=new Map()
for(const [,id] of body.matchAll(/\bid="([^"]+)"/g)){
 assert(!dom.has(id),'Duplicate id '+id)
 dom.set(id,{value:'',innerHTML:'',textContent:'',attrs:{},
  setAttribute(name,v){this.attrs[name]=v},removeAttribute(name){delete this.attrs[name]}})
}
const get=id=>{assert(dom.has(id),'Missing id '+id);return dom.get(id)}
for(const [,id,opts] of body.matchAll(/<select id="([^"]+)"[^>]*>([\s\S]*?)<\/select>/g)){
 get(id).value=opts.match(/<option value="([^"]+)"/)[1]
}
const downloads=[]
let blob
const document={
 getElementById:get,
 createElement(tag){assert.equal(tag,'a');return {click(){downloads.push(this.download)}}}
}
const context=vm.createContext({
 document,Blob,setTimeout:fn=>fn(),
 URL:{createObjectURL(b){blob=b;return 'blob:file'},revokeObjectURL(){}}
})
vm.runInContext(script.split('</script>')[0],context,{filename:'species-inline.js'})
const {report,methods,summaryRows}=vm.runInContext('({report,methods,summaryRows})',context)
const panels=['yeast','human','ecoli']
const ids=Object.keys(methods)
assert.equal(ids.length,12)
assert.equal(get('metric').value,'matched')
assert.equal(get('trial').value,'avg')
assert.equal(get('scores').innerHTML.split('<tr').length,12)
assert.equal(get('degree').innerHTML.split('<tr').length,2)
assert.equal(get('weights').innerHTML.split('<tr').length,10)
assert.equal(get('overview').innerHTML.split('<article>').length,4)
assert(get('warning').innerHTML.includes(report.ecoli.test_papers+' papers'))
assert(get('scores').innerHTML.includes('Spring layout (ours)'))
assert(!get('degree').innerHTML.includes('href='))
assert.equal((get('scores').innerHTML.match(/href="https:/g)||[]).length,8)
for(const [,id] of get('scores').innerHTML.matchAll(/href="#([^"]+)"/g))get(id)
for(const key of panels){
 const d=report[key]
 assert.equal(d.weights.length,3)
 for(const weights of d.weights){
  assert.equal(weights.length,5)
  assert(weights.every(w=>[0,1,2.5,5,10,25,50,100].includes(w)))
 }
 assert(d.sample<=d.single&&d.sample<=6*d.test_papers)
 assert(d.matched_papers>0&&d.matched_papers<=d.test_papers)
 assert(d.matched_pairs<=d.sample&&d.matched_dirs<=2*d.matched_pairs&&d.matched_dirs>=d.matched_pairs)
 assert.equal(Object.keys(d.models).length,12)
 for(const id of ids){
  const v=d.models[id]
  assert.equal(v.seeds.length,3)
  for(const x of [v.matched,v.low,v.high,v.all_partners,v.top5,v.warm,...v.seeds])assert(x>=0&&x<=1&&Number.isFinite(x))
  for(const x of [v.gap,v.glow,v.ghigh])assert(x>=-1&&x<=1&&Number.isFinite(x))
  assert(v.low<=v.high&&v.glow<=v.ghigh)
  assert(Math.abs(v.gap-(d.models.Mobile.matched-v.matched))<0.00001)
 }
}
let checked=0
for(const field of ['matched','all_partners','top5','gap','warm']){
 get('metric').value=field
 get('metric').onchange()
 assert.equal(get('trial').disabled,field!=='matched')
 if(field!=='matched')assert.equal(get('trial').value,'avg')
 for(const trial of field==='matched'?['avg','0','1','2']:['avg']){
  get('trial').value=trial
  get('trial').onchange()
  for(const key of panels){
   get('sort').value=key
   get('sort').onchange()
   for(const sign of [1,-1]){
    if(sign===-1)get('order-'+key).onclick()
    const rows=[...get('scores').innerHTML.matchAll(/<tr data-method="([^"]+)"[^>]*>(.*?)<\/tr>/g)]
    assert.equal(rows.length,11)
    assert.equal(get('th-'+key).attrs['aria-sort'],sign===1?'descending':'ascending')
    const value=v=>trial==='avg'?v[field]:v.seeds[+trial]
    let previous=Infinity
    for(const [,id,content] of rows){
     const current=sign*value(report[key].models[id])
     assert(current<=previous,'Wrong sort order')
     previous=current
     const scores=[...content.matchAll(/<strong>(.*?)<\/strong>/g)].map(x=>x[1])
     assert.equal(scores.length,3)
     panels.forEach((s,i)=>assert(Math.abs(parseFloat(scores[i])-100*value(report[s].models[id]))<=.051))
     assert.equal(content.includes('<small>'),field==='gap'||(field==='matched'&&trial==='avg'))
    }
    for(const node of dom.values())assert(!/NaN|undefined|Infinity/.test(node.innerHTML+node.textContent))
    checked++
   }
  }
 }
}
const rows=summaryRows()
assert.equal(rows.length,37)
for(const row of rows)assert.equal(row.length,rows[0].length)
get('export').onclick()
assert.deepEqual(downloads,['species-comparison.csv'])
blob.text().then(csv=>{
 assert.equal(csv,rows.map(row=>row.join(',')).join('\r\n'))
 console.log('Passed '+checked+' species comparison states, 45 selected weights and 36 exported method scores.')
}).catch(e=>{console.error(e);process.exitCode=1})
