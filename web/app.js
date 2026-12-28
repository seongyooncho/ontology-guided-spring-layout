
const cv=__FOLDS__,data=__DATA__,src=__FRAME__,map=__MAP__,q=id=>document.getElementById(id)

const num=x=>x.toLocaleString('en-US',{maximumFractionDigits:1}),metric=(x,k)=>x.toFixed(k==='ap'||k==='auc'?3:1)
const tabs=['overview','explorer','benchmark','pairs','methods']
let loaded=false,request=null,ready=false
function route(){
 const hash=location.hash.slice(1),id=tabs.includes(hash)?hash:'overview'
 for(let t of tabs)q(t).hidden=t!==id
 document.body.dataset.page=id
 for(let a of document.querySelectorAll('nav a')){if(a.hash==='#'+id)a.setAttribute('aria-current','page');else a.removeAttribute('aria-current')}
 let w=q('screen')
 function notify(){if(ready){w.contentWindow.postMessage(id==='explorer'?request||['draw']:['stop'],'*');request=null}}
 if(id==='explorer'&&!loaded){loaded=true;w.onload=()=>{ready=true;if(q('explorer').hidden)w.contentWindow.postMessage(['stop'],'*');else notify()};w.srcdoc=src}
 else notify()
 window.scrollTo(0,0)
}
window.addEventListener('hashchange',route)
function download(name,rows){
 const a=document.createElement('a'),url=URL.createObjectURL(new Blob([rows.map(r=>r.join(',')).join('\r\n')],{type:'text/csv;charset=utf-8'}))
 a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),2000)
}
const track=x=>'<div class="track"><i style="width:'+x+'%"></i></div>'
q('meanHits').textContent=cv.stats.Mobile.k100.toFixed(1)
q('ncnRatio').textContent=(100*cv.stats.Mobile.k100/cv.stats.NCN.k100).toFixed(1)+'%'
q('comparison').innerHTML=['NCN','Mobile','PPI','Random'].map(id=>{
 const random=id==='Random', ours=id==='Mobile'
 const x=random?cv.stats.Mobile.h*100/cv.stats.Mobile.n:cv.stats[id].k100
 const label=random?'Random':(ours?'Ours':names[id])+' '+methodYear(id)
 return '<div class="measure '+(ours?'mainline':'')+'"><span>'+label+'</span>'+track(x)+'<strong>'+x.toFixed(1)+'</strong></div>'
}).join('')
function renderFold(){
 let f=q('foldNo').value,avg=f==='avg',k=+q('cut').value,top='k'+k,by=q('foldBy').value==='hits'?top:q('foldBy').value
 let r=avg?cv.stats:Object.fromEntries(Object.entries(cv.byfold).map(([m,t])=>[m,t[+f]])),a=r.Mobile
 let list=Object.keys(r).sort((m,n)=>r[n][by]-r[m][by]),scale=by===top?Math.min(a.h,k):1
 let val=(m,c)=>metric(r[m][c],c)+(avg?' ± '+metric(r[m].std[c],c):'')
 q('foldLabel').textContent=by===top?'Shortlist recovery':by==='ap'?'Average precision':'Pairwise ranking'
 q('top').textContent='Top '+k
 q('foldWeights').innerHTML=cv.selected.map((pct,i)=>
  '<li'+(!avg&&i===+f?' aria-current="true"':'')+'><span class="smallcap">Fold '+(i+1)+'</span>'+
  '<strong>'+pct+'%</strong>'+(pct===0?'<small>PPI only</small>':'')+'</li>'
 ).join('')
 q('cvStat').innerHTML=[['Hidden links',num(a.h)],['Candidate pairs',num(a.n)],['Our layout hits',num(a[top])+' <small>/ '+k+'</small>'],['Random expectation',(a.h*k/a.n).toFixed(2)]].map(([l,v])=>'<div><span class="smallcap">'+l+'</span><b>'+v+'</b></div>').join('')
 q('foldScores').innerHTML=list.map(m=>'<tr class="'+(m==='Mobile'?'hl':'')+'"><td>'+methodLink(m)+'</td><td>'+methodYear(m)+'</td><td>'+track(100*r[m][by]/scale)+'</td>'+['ap','auc',top].map(c=>'<td>'+val(m,c)+'</td>').join('')+'</tr>').join('')
}
for(let key of ['foldNo','foldBy','cut'])q(key).onchange=renderFold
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
q('scoreCSV').onclick=()=>download('link-recovery.csv',[['fold','model','candidates','hidden','AP','AUC','top20','top50','top100','top500','selected_go_pct'],...Object.entries(cv.byfold).flatMap(([m,t])=>t.map((r,i)=>[i+1,names[m],r.n,r.h,r.ap,r.auc,r.k20,r.k50,r.k100,r.k500,m==='Mobile'?cv.selected[i]:'']))])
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
function openPair(i){request=['2026',...found[i].slice(0,2)];location.hash='explorer'}
q('save').onclick=()=>download('candidate-ranks-2026.csv',[['protein_a','protein_b',...data.models.map(m=>names[m])],...found])
q('find').oninput=search;q('sort').onchange=search
__PREVIEW__
renderFold();search();route()
