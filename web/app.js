
const cv=__FOLDS__,data=__DATA__,src=__FRAME__,map=__MAP__,q=id=>document.getElementById(id)
const names={Mobile:'Spring layout (ours)',PPI:'PPI springs',NoIPI:'Spring layout without IPI',Ontology:'GO springs',JaccardGO:'GO overlap',GAE:'GAE',GAE_GO:'GAE + GO',L3N:'L3N′',NCN:'NCN',CN:'Common neighbors',LR:'Structural LR'}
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
q('comparison').innerHTML=[['NCN',cv.stats.NCN.k100],['PPI springs',cv.stats.PPI.k100],['Ours',cv.stats.Mobile.k100],['Random',cv.stats.Mobile.h*100/cv.stats.Mobile.n]].map(([m,x])=>'<div class="measure '+(m==='Ours'?'mainline':'')+'"><span>'+m+'</span>'+track(x)+'<strong>'+x.toFixed(1)+'</strong></div>').join('')
function renderFold(){
 let f=q('foldNo').value,avg=f==='avg',k=+q('cut').value,top='k'+k,by=q('foldBy').value==='hits'?top:q('foldBy').value
 let r=avg?cv.stats:Object.fromEntries(Object.entries(cv.byfold).map(([m,t])=>[m,t[+f]])),a=r.Mobile
 let list=Object.keys(r).sort((m,n)=>r[n][by]-r[m][by]),scale=by===top?Math.min(a.h,k):1
 let val=(m,c)=>metric(r[m][c],c)+(avg?' ± '+metric(r[m].std[c],c):'')
 q('foldLabel').textContent=by===top?'Shortlist recovery':by==='ap'?'Average precision':'Pairwise ranking'
 q('top').textContent='Top '+k
 q('cvStat').innerHTML=[['Hidden links',num(a.h)],['Candidate pairs',num(a.n)],['Our layout hits',num(a[top])+' <small>/ '+k+'</small>'],['Random expectation',(a.h*k/a.n).toFixed(2)]].map(([l,v])=>'<div><span class="smallcap">'+l+'</span><b>'+v+'</b></div>').join('')
 q('foldScores').innerHTML=list.map(m=>'<tr class="'+(m==='Mobile'?'hl':'')+'"><td>'+names[m]+'</td><td>'+track(100*r[m][by]/scale)+'</td>'+['ap','auc',top].map(c=>'<td>'+val(m,c)+'</td>').join('')+'</tr>').join('')
}
for(let key of ['foldNo','foldBy','cut'])q(key).onchange=renderFold
q('scoreCSV').onclick=()=>download('link-recovery.csv',[['fold','model','candidates','hidden','AP','AUC','top20','top50','top100','top500'],...Object.entries(cv.byfold).flatMap(([m,t])=>t.map((r,i)=>[i+1,names[m],r.n,r.h,r.ap,r.auc,r.k20,r.k50,r.k100,r.k500]))])
let found=[],pg=0
q('sort').innerHTML=Object.keys(names).map(m=>'<option value="'+m+'">'+names[m]+'</option>').join('')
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
