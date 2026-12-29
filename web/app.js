
const balanced=__BALANCED__
const cv=__FOLDS__,paperCV=__PAPER_CV__,data=__DATA__,src=__FRAME__,map=__MAP__,q=id=>document.getElementById(id)

const num=x=>x.toLocaleString('en-US',{maximumFractionDigits:1}),metric=(x,k)=>x.toFixed(k==='ap'||k==='auc'?3:1)
// Every chapter remains in the document. Deep links also open the relevant detail.
const viewer=q('explorer'),screenFrame=q('screen')
let loaded=false,request=null,ready=false
function refreshScene(){
 if(!viewer.open){
  if(ready)screenFrame.contentWindow.postMessage(['stop'],'*')
  return
 }
 if(!loaded){
  loaded=true
  screenFrame.onload=()=>{ready=true;refreshScene()}
  screenFrame.srcdoc=src
 }else if(ready){
  screenFrame.contentWindow.postMessage(request||['draw'],'*')
  request=null
 }
}
viewer.ontoggle=refreshScene
function route(){
 const hash=location.hash.slice(1)
 if(!hash)return
 let id=hash
 if(['benchmark','benchmark-links','benchmark-papers'].includes(hash)){
  id='benchmark'
  q('split').value=hash==='benchmark'?'balanced':hash.slice(10)
  showStudy()
 }
 if(['explorer','pairs','benchmark','methods'].includes(id)){
  q(id).open=true
  if(id==='explorer')refreshScene()
  q(id).scrollIntoView?.({block:'start'})
 }
}
window.addEventListener('hashchange',route)
function download(name,rows){
 const a=document.createElement('a'),url=URL.createObjectURL(new Blob([rows.map(r=>r.join(',')).join('\r\n')],{type:'text/csv;charset=utf-8'}))
 a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),2000)
}
const track=x=>'<div class="track"><i style="width:'+x+'%"></i></div>'
const pct=v=>(100*v).toFixed(1)+'%'
const interval=r=>pct(r.low)+'–'+pct(r.high)
const gap=v=>(v>=0.0005?'+':'')+(100*v).toFixed(1)
const modelLabel=m=>m==='Degree'?'Degree control':names[m]
const primaryOrder=Object.keys(names).sort((a,b)=>balanced.models[b].matched-balanced.models[a].matched)
const allModels=[...primaryOrder,'Degree']
function renderBalanced(){
 const ours=balanced.models.Mobile
 q('overviewScore').textContent=q('matchedScore').textContent=pct(ours.matched)
 q('matchedRange').textContent=interval(ours)
 q('balancedPreview').innerHTML=['Mobile','PPI','NCN','CN'].sort((a,b)=>balanced.models[b].matched-balanced.models[a].matched).map(id=>{
  const x=balanced.models[id].matched
  const label={Mobile:'Ours',PPI:'PPI springs',NCN:'NCN',CN:'Common neighbors'}[id]
  return '<div class="measure '+(id==='Mobile'?'mainline':'')+'"><span>'+label+'</span>'+track(100*x)+'<strong>'+pct(x)+'</strong></div>'
 }).join('')
 function row(id){
  const r=balanced.models[id],degree=id==='Degree'
  const chart='<div class="range-line" aria-hidden="true"><span style="left:'+pct(r.low)+';width:'+pct(r.high-r.low)+'"></span><i style="left:'+pct(r.matched)+'"></i></div>'
  return '<tr class="'+(id==='Mobile'?'hl':'')+'"><td>'+(degree?modelLabel(id):methodLink(id))+'</td><td>'+(degree?'':methodYear(id))+'</td><td>'+pct(r.matched)+'</td><td>'+chart+'</td><td>'+interval(r)+'</td><td>'+pct(r.all_partners)+'</td><td>'+pct(r.top5)+'</td></tr>'
 }
 q('matchedRows').innerHTML=primaryOrder.map(row).join('')
 q('degreeControl').innerHTML=row('Degree')
 q('pairedRows').innerHTML=Object.entries(balanced.deltas).map(([id,d])=>
  '<tr><td>'+methodLink(id)+'</td><td>'+gap(d.diff)+'</td><td>'+gap(d.low)+' to '+gap(d.high)+'</td></tr>'
 ).join('')
 q('balancedWeights').innerHTML=balanced.weights.map((weights,i)=>
  '<tr><td>'+(1402026+i)+'</td>'+weights.map(w=>'<td>'+w+'%</td>').join('')+'</tr>'
 ).join('')
 q('repeatScores').innerHTML=allModels.map(id=>
  '<tr class="'+(id==='Mobile'?'hl':'')+'"><td>'+modelLabel(id)+'</td>'+balanced.models[id].seeds.map(v=>'<td>'+pct(v)+'</td>').join('')+'</tr>'
 ).join('')
}
function exportBalanced(){
 const header=['model','matched','low','high','all_partners','top5','seed_1402026','seed_1402027','seed_1402028','ours_minus_model','difference_low','difference_high']
 const body=allModels.map(id=>{
  const r=balanced.models[id],d=balanced.deltas[id]
  return [modelLabel(id),r.matched,r.low,r.high,r.all_partners,r.top5,...r.seeds,d?.diff??'',d?.low??'',d?.high??'']
 })
 return [header,...body]
}
q('balancedCSV').onclick=()=>download('partner-ranking.csv',exportBalanced())
renderBalanced()
q('meanHits').textContent=cv.stats.Mobile.k100.toFixed(1)
q('ncnRatio').textContent=(100*cv.stats.Mobile.k100/cv.stats.NCN.k100).toFixed(1)+'%'
q('panelComparison').innerHTML=['NCN','Mobile','PPI','Random'].map(id=>{
 const random=id==='Random', ours=id==='Mobile'
 const x=random?cv.stats.Mobile.h*100/cv.stats.Mobile.n:cv.stats[id].k100
 const label=random?'Random':(ours?'Ours':names[id])+' '+methodYear(id)
 return '<div class="measure '+(ours?'mainline':'')+'"><span>'+label+'</span>'+track(x)+'<strong>'+x.toFixed(1)+'</strong></div>'
}).join('')
const mean=values=>values.reduce((sum,v)=>sum+v,0)/values.length
const sampleSD=(values,average)=>Math.sqrt(values.reduce((sum,v)=>sum+(v-average)**2,0)/(values.length-1))
const recall=(r,top)=>r[top]/r.h
const averageRecall=(study,m,top)=>mean(study.byfold[m].map(r=>recall(r,top)))
const currentStudy=()=>q('split').value==='links'?cv:paperCV
function renderPaperProfile(k,f){
 const top='k'+k
 q('paperSummary').textContent='The paper groups are similar in size, but the number of hidden links ranges from 26 to 218. A single paper provides the only evidence for 153 of the 218 links in fold 5. Each fold counts equally in the mean.'
 const total=paperCV.meta.reduce((n,r)=>n+r.hidden,0)
 const pooled=m=>{
  const hits=paperCV.byfold[m].reduce((sum,r)=>sum+r[top],0)
  return num(hits)+' of '+total+' ('+(100*hits/total).toFixed(1)+'%)'
 }
 q('paperPooled').textContent='Across five shortlists of '+k+' pairs, our layout recovers '+pooled('Mobile')+', common neighbors recovers '+pooled('CN')+' and NCN recovers '+pooled('NCN')+'. In this pooled recall, fold 5 carries '+(100*paperCV.meta[4].hidden/total).toFixed(1)+'% of the weight. In the mean recall above, each fold carries 20%.'
 q('paperOurs').textContent='Ours @'+k
 q('paperCN').textContent='CN @'+k
 q('paperNCN').textContent='NCN @'+k
 q('paperRows').innerHTML=paperCV.meta.map((row,i)=>
  '<tr'+(f===String(i)?' class="hl"':'')+'><td>Fold '+(i+1)+'</td>'+
  [row.papers,row.train,row.overlap,row.hidden,row.annotations,...['Mobile','CN','NCN'].map(m=>paperCV.byfold[m][i][top])]
  .map(v=>'<td>'+num(v)+'</td>').join('')+'</tr>'
 ).join('')
}
function compareSplits(k){
 const top='k'+k
 q('compareNote').textContent='Each column averages all five folds. Recall measures the share of hidden links recovered in the first '+k+' pairs. The two tests differ in their target pairs, the amount of training evidence and the GO data available to the models.'
 q('linkRecall').textContent='Links · Recall@'+k
 q('paperRecall').textContent='Papers · Recall@'+k
 const ids=Object.keys(paperCV.stats).sort((a,b)=>averageRecall(paperCV,b,top)-averageRecall(paperCV,a,top))
 q('splitScores').innerHTML=ids.map(m=>'<tr class="'+(m==='Mobile'?'hl':'')+'"><td>'+methodLink(m)+'</td>'+
  [cv,paperCV].map(t=>'<td>'+(100*averageRecall(t,m,top)).toFixed(1)+'%</td>').join('')+
  [cv,paperCV].map(t=>'<td>'+metric(t.stats[m].auc,'auc')+'</td>').join('')+'</tr>'
 ).join('')
}
function renderFold(){
 const study=currentStudy(),papers=study===paperCV
 const f=q('foldNo').value,avg=f==='avg',k=+q('cut').value,top='k'+k,by=q('foldBy').value==='hits'?top:q('foldBy').value
 const r=avg?study.stats:Object.fromEntries(Object.entries(study.byfold).map(([m,t])=>[m,t[+f]])),a=r.Mobile
 const visibleFolds=avg?study.byfold.Mobile:[a]
 const random=mean(visibleFolds.map(row=>row.h*k/row.n))
 const scale=by===top?mean(visibleFolds.map(row=>Math.min(row.h,k))):1
 const score=m=>by==='recall'?(avg?averageRecall(study,m,top):recall(r[m],top)):r[m][by]
 const list=Object.keys(r).sort((m,n)=>score(n)-score(m))
 const val=(m,c)=>metric(r[m][c],c)+(avg?' ± '+metric(r[m].std[c],c):'')
 function recallValue(m){
  if(!avg)return (100*recall(r[m],top)).toFixed(1)
  const values=study.byfold[m].map(row=>100*recall(row,top)),average=mean(values)
  return average.toFixed(1)+' ± '+sampleSD(values,average).toFixed(1)
 }
 q('splitIntro').textContent=papers?
  'We held out whole papers. Only 391 of 1,051 links disappeared when we removed their papers. Each test ranked those missing from its training graph alongside 8,679 unreported pairs. We also removed GO evidence citing the held-out papers.':
  'We split 1,051 links into five groups. Each model ranked the same 210 or 211 hidden links alongside 8,679 pairs with no record in the 2026 snapshot. Each link was hidden once.'
 q('paperProfile').hidden=!papers
 q('linkDiagnostics').hidden=papers
 q('foldLabel').textContent=by===top?'Shortlist hits':by==='recall'?'Shortlist recall':by==='ap'?'Average precision':'Pairwise ranking'
 q('shortlistHeader').textContent='Top '+k
 q('recallHead').textContent='Recall@'+k+' (%)'
 q('foldWeights').innerHTML=study.selected.map((pct,i)=>
  '<li'+(!avg&&i===+f?' aria-current="true"':'')+'><span class="smallcap">Fold '+(i+1)+'</span>'+
  '<strong>'+pct+'%</strong>'+(pct===0?'<small>PPI only</small>':'')+'</li>'
 ).join('')
 q('cvStat').innerHTML=[[avg?'Mean hidden links':'Hidden links',num(a.h)],[avg?'Mean candidates':'Candidate pairs',num(a.n)],['Our layout hits',num(a[top])+' <small>/ '+k+'</small>'],['Random expectation',random.toFixed(2)]].map(([l,v])=>'<div><span class="smallcap">'+l+'</span><b>'+v+'</b></div>').join('')
 q('metricNote').textContent=(avg?'Counts are means per fold. We average recall after dividing each fold’s hits by its hidden links.':'Recall divides the number of hits by the '+num(a.h)+' hidden links in this fold.')+
  (papers?' Test folds vary in size. A fold with 26 hidden links can score at most 26 hits in any shortlist.':'')
 q('foldScores').innerHTML=list.map(m=>'<tr class="'+(m==='Mobile'?'hl':'')+'"><td>'+methodLink(m)+'</td><td>'+methodYear(m)+'</td><td>'+track(100*score(m)/scale)+'</td>'+['ap','auc',top].map(c=>'<td>'+val(m,c)+'</td>').join('')+'<td>'+recallValue(m)+'</td></tr>').join('')
 if(papers)renderPaperProfile(k,f)
 compareSplits(k)
}
for(let key of ['foldNo','foldBy','cut'])q(key).onchange=renderFold
function showStudy(){
 const choice=q('split').value,primary=choice==='balanced'
 q('balancedView').hidden=!primary
 q('foldView').hidden=primary
 q('studyQuestion').textContent=primary?'Can the model pick out a hidden partner when the alternatives have similar numbers of known links?':
  choice==='papers'?'How many links can a network-wide shortlist recover when we withhold whole papers?':'How many links can a shortlist recover when we hide individual interactions at random?'
 if(!primary)renderFold()
}
for(const id of ['benchmark-papers','benchmark-links']){
 q(id).onclick=event=>{
  event.preventDefault()
  q('split').value=id.slice(10)
  showStudy()
  window.history?.replaceState(null,'','#'+id)
  q('split').scrollIntoView?.({block:'center'})
 }
}
q('split').onchange=()=>{
 showStudy()
 const hash=q('split').value==='balanced'?'#benchmark':'#benchmark-'+q('split').value
 window.history?.replaceState(null,'',hash)
}
// These are separate experiments with the same evaluation pairs in each fold.
const sweep=__SWEEP__
const levels=[...new Set(sweep.map(r=>r.ppi_pct))].sort((a,b)=>b-a)
const retention=q('retention')
retention.innerHTML=levels.map(pct=>{
 const links=sweep.find(r=>r.ppi_pct===pct).links
 return '<option value="'+pct+'">'+pct+'% · '+links.toFixed(1)+' links per fold</option>'
}).join('')
retention.value='100'
function renderSweep(){
 const tested=sweep.filter(r=>r.ppi_pct===+retention.value).sort((a,b)=>a.go_pct-b.go_pct)
 const best=Math.max(...tested.map(r=>r.k100))
 const winners=tested.filter(r=>r.k100===best).map(r=>r.go_pct+'%')
 const bestWeights=winners.length===1?winners[0]+' GO weight led':winners.slice(0,-1).join(', ')+' and '+winners.at(-1)+' GO weights tied'
 q('sweepSummary').textContent=bestWeights+' with '+best.toFixed(1)+' hits per 100 on average.'
 q('sweepRows').innerHTML=tested.map(r=>
  '<tr class="'+(r.k100===best?'hl':'')+'"><td>'+r.go_pct+'%</td>'+
  '<td><div class="sweep-hits">'+track(r.k100)+'<span>'+metric(r.k100,'k100')+'</span></div></td>'+
  '<td>'+metric(r.ap,'ap')+'</td><td>'+metric(r.auc,'auc')+'</td></tr>'
 ).join('')
}
retention.onchange=renderSweep
renderSweep()
function exportFolds(){
 const study=currentStudy(),papers=study===paperCV
 const header=['fold','model','candidates','hidden','AP','AUC','top20','top50','top100','top500','selected_go_pct','split','test_papers','training_links','already_known','go_links_kept','go_links_removed','recall20','recall50','recall100','recall500']
 const rows=Object.entries(study.byfold).flatMap(([m,t])=>t.map((r,i)=>{
  const info=papers?study.meta[i]:{papers:'',train:1051-r.h,overlap:'',annotations:2031,removed:0}
  return [i+1,names[m],r.n,r.h,r.ap,r.auc,r.k20,r.k50,r.k100,r.k500,m==='Mobile'?study.selected[i]:'',papers?'papers':'links',info.papers,info.train,info.overlap,info.annotations,info.removed,...[20,50,100,500].map(k=>recall(r,'k'+k))]
 }))
 return [header,...rows]
}
q('scoreCSV').onclick=()=>download(currentStudy()===paperCV?'paper-holdout.csv':'link-recovery.csv',exportFolds())
let found=[],pg=0
q('sort').innerHTML=Object.keys(names).map(methodOption).join('')
const rows=data.pairs,index=m=>2+data.models.indexOf(m)
function search(){
 let s=q('find').value.trim().toUpperCase().split(/[\s,;/–↔]+/).filter(Boolean),j=index(q('sort').value)
 found=rows.filter(r=>{let tags=[r[0],r[1],data.ids[r[0]],data.ids[r[1]]].join(' ').toUpperCase();return s.every(w=>tags.includes(w))}).sort((a,b)=>a[j]-b[j])
 page(0);q('save').disabled=!found.length
}
function page(p){
 pg=p;let st=p*12,cols=[...new Set([q('sort').value,...Object.keys(names)])]
 q('pairHead').innerHTML='<tr><th>Open pair in 3D ↗</th>'+cols.map(m=>'<th>'+ (m==='Mobile'?'Ours':names[m])+'</th>').join('')+'</tr>'
 q('pairRows').innerHTML=found.slice(st,st+12).map((r,i)=>'<tr><td><button class="jump" onclick="openPair('+(st+i)+')">'+r[0]+' – '+r[1]+'</button></td>'+cols.map(m=>'<td class="'+(m==='Mobile'?'accent':'')+'">'+num(r[index(m)])+'</td>').join('')+'</tr>').join('')
 q('paging').innerHTML=(found.length?num(st+1)+'–'+num(Math.min(st+12,found.length))+' of '+num(found.length):'No matching pairs')+' <button onclick="page(pg-1)" '+(p?'':'disabled')+'>Previous</button><button onclick="page(pg+1)" '+(st+12>=found.length?'disabled':'')+'>Next</button>'
}
function openPair(i){
 request=['2026',...found[i].slice(0,2)]
 if(location.hash==='#explorer')route()
 else location.hash='#explorer'
}
q('save').onclick=()=>download('candidate-ranks-2026.csv',[['protein_a','protein_b',...data.models.map(m=>names[m])],...found])
q('find').oninput=search;q('sort').onchange=search
__PREVIEW__
renderFold();showStudy();search();route()
