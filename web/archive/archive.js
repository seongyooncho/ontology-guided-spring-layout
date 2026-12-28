
const data=__DATA__,src=__FRAME__,swaps=__SWAP__,q=id=>document.getElementById(id),num=x=>x.toLocaleString('en-US',{maximumFractionDigits:1}),fmt=x=>x.toFixed(3)
let load=false,found=[],pg=0
const weightLabel=y=>data[y].weight+'% GO'+(data[y].weight===0?' (PPI only)':'')
function describeWindows(){
 const windows=[['early','2006',39],['late','2021',9]]
 const descriptions=[]
 for(const [id,y,fixed] of windows){
  const all=data[y].report.All.Mobile
  q(id).innerHTML='<b>'+y+' → 2026 · '+weightLabel(y)+'</b>'+
   '<span class="detail">'+num(all.h)+' later reports among '+num(all.n)+' pairs</span>'+
   '<strong>'+num(all.k100)+' <small>/ 100</small></strong>'
  descriptions.push('The '+y+' network scored '+num(all.k100)+' hits in the top 100 at '+weightLabel(y)+', compared with '+fixed+' at the original 100% GO weight.')
 }
 q('historicalWeights').textContent=descriptions.join(' ')
 const recent=data['2021'].report,first=recent.All.Mobile.h,remaining=recent.Without2023.Mobile.h
 q('studyImpact').textContent=(first-remaining)+' of the '+first+' later reports in the 2021 window came only from the Michaelis study. Removing those pairs leaves '+remaining+' reports.'
 const cold=data['2006'].report.Cold
 q('coldImpact').textContent='In 2006, 25 proteins had no recorded partner. Among pairs involving these proteins, our layout at '+weightLabel('2006')+' scored '+num(cold.Mobile.k100)+' hits in the top 100. NCN scored '+num(cold.NCN.k100)+'.'
}
function show(id,y,a,b){
 for(let t of ['benchmark','pairs','swap','viz','methods'])q(t).hidden=t!==id
 for(let btn of document.querySelectorAll('[data-id]'))btn.setAttribute('aria-pressed',id===btn.dataset.id)
 const w=q('screen')
 if(id==='viz'){
 let msg=[y||(!load?q('year').value:'draw'),a,b]
 if(load)w.contentWindow.postMessage(msg,'*')
 else {w.onload=()=>{w.contentWindow.postMessage(msg,'*');w.onload=null};w.srcdoc=src;load=true}
 }else if(load)w.contentWindow.postMessage(['stop'],'*')
 if(id==='pairs'&&y){q('pairYear').value=y;q('find').value='';search()}
 window.scrollTo(0,0)
}
for(let btn of document.querySelectorAll('[data-id]'))btn.onclick=()=>show(btn.dataset.id)
function selectCase(y,f){q('year').value=y;q('filter').value=f;q('metric').value='ap';q('count').value='100';render();window.scrollTo(0,0)}
const reasons={All:'Each pair was absent from the training network. Pairs with earlier published evidence are excluded.',Without2023:'Pairs supported only by the Michaelis et al. screen are omitted. Other studies remain in the evaluation.',Cold:'At least one endpoint had no recorded partner in the panel at training time. Topological scores often tie here.',Connected:'Each endpoint had one or more partners within the panel. They need not share a connected component.',TwoPapers:'Later reports need at least two different PubMed IDs. The small number of repeat reports limits interpretation.',Frozen:'Older backfilled evidence stays in its original rank without counting as a later hit. This shows the list a historical user could have seen.'}
function render(){
 let y=q('year').value,f=q('filter').value,N=Number(q('count').value),h='k'+N,sort=q('metric').value==='k'?h:q('metric').value,r=data[y].report[f],a=r.Mobile,base=a.h*N/a.n
 let list=Object.keys(r).sort((i,j)=>r[j][sort]-r[i][sort]),lead=list[0],metric=sort==='auc'?'Rank AUC':sort==='ap'?'Average precision':'Hits in the top '+N,scale=sort===h?Math.max(1,r[lead][h]):1
 for(let [id,yr] of [['early','2006'],['late','2021']])q(id).setAttribute('aria-pressed',y===yr&&f==='All'&&N===100?'true':'false')
 q('metrics').innerHTML=[['Candidate pairs',num(a.n)],['Later reports',num(a.h)],['Our layout hits',num(a[h])+' <span>/ '+N+'</span>'],['Random expectation',base.toFixed(2)]].map(([k,v])=>'<div><span class="key">'+k+'</span><b>'+v+'</b></div>').join('')
 q('axis').textContent=metric;q('barName').textContent='Relative score';q('limit').textContent='Top '+N
 q('scores').innerHTML=list.map(m=>'<tr class="'+(m==='Mobile'?'hl':'')+'"><td>'+methodLink(m)+'</td><td>'+methodYear(m)+'</td><td><div class="meter"><i style="display:block;width:'+100*r[m][sort]/scale+'%"></i></div></td><td>'+fmt(r[m].ap)+'</td><td>'+fmt(r[m].auc)+'</td><td>'+num(r[m][h])+'</td></tr>').join('')
 const rank=1+list.filter(k=>r[k][sort]>a[sort]).length
 const tied=list.filter(k=>k!=='Mobile'&&r[k][sort]===a[sort]).map(k=>names[k])
 const leaders=list.filter(k=>r[k][sort]===r[lead][sort]).map(k=>names[k])
 const expectation=base>0?', or '+(a[h]/base).toFixed(1)+'× the random expectation':''
 q('explain').innerHTML='<span class="big">'+rank+' of '+list.length+(tied.length?' (tie)':'')+'</span>'+
  '<p><strong>'+weightLabel(y)+'</strong> selected on the '+y+' training links. Our layout finds '+num(a[h])+' later reports in '+N+' candidates'+expectation+'.</p>'+
  (tied.length?'<p>Shared rank with '+tied.join(', ')+' by '+metric.toLowerCase()+'.</p>':'')+
  '<h3>Leading score</h3><p>'+leaders.join(', ')+' · '+(sort===h?num(r[lead][sort])+' hits':fmt(r[lead][sort]))+'. The models share one evaluation set. Their inputs differ.</p>'
 q('filterName').textContent=y+' snapshot · '+num(data[y].edges)+' links'
 q('reason').innerHTML=reasons[f]+(a.h<25?'<br><strong>Only '+a.h+' reports qualify. Comparisons are unstable.</strong>':'')+'<br><br><button class="link" onclick="show(\'pairs\','+y+')">View all '+y+' test hits →</button>'
}
for(let k of ['year','filter','metric','count'])q(k).onchange=render
q('swaps').innerHTML=swaps.map(([x,y,a,p,h],i)=>'<tr class="'+(i===3?'hl':'')+'"><td>'+x+'</td><td>'+(y==='Scaled'?'2021 · scaled':y)+'</td><td>'+fmt(+a)+'</td><td>'+fmt(+p)+'</td><td>'+h+'</td></tr>').join('')
q('sort').innerHTML=Object.keys(names).map(methodOption).join('')
function search(){
 let y=q('pairYear').value,D=data[y],s=q('find').value.trim().toUpperCase(),j=5+D.models.indexOf(q('sort').value)
 q('caption').textContent='The '+num(D.hits)+' pairs below had later evidence in the 2026 archive. Each rank is out of '+num(D.n)+' eligible pairs at the '+y+' cutoff. Our layout uses '+weightLabel(y)+'.'
 found=D.pairs.filter(r=>(r[0]+' '+r[1]+' '+r[3]).toUpperCase().includes(s)).sort((a,b)=>a[j]-b[j]);page(0)
}
function page(p){
 let y=q('pairYear').value,D=data[y],st=10*p
 pg=p
 let cols=Array.from(new Set([q('sort').value,'Mobile','L3N','NCN','CN','PPI','GAE_GO','LR',...D.models]))
 q('pairHead').innerHTML='<tr><th>Open in 3D ↗</th>'+cols.map(m=>'<th>'+names[m]+'</th>').join('')+'<th>Year</th><th>PubMed</th>'+'</tr>'
 q('pairRows').innerHTML=found.slice(st,st+10).map((r,i)=>'<tr><td><button class="link" onclick="openPair('+(st+i)+')">'+r[0]+' – '+r[1]+'</button></td>'+cols.map(m=>'<td class="'+(m==='Mobile'?'hi':'')+'">'+num(r[D.models.indexOf(m)+5])+'</td>').join('')+'<td>'+r[2]+'</td><td><a target="_blank" rel="noopener" href="https://pubmed.ncbi.nlm.nih.gov/'+r[3]+'/">'+r[3]+'</a></td></tr>').join('')
 q('paging').innerHTML=(found.length?num(st+1)+'–'+num(Math.min(st+10,found.length))+' of '+num(found.length):'No matching pairs')+' <button onclick="page(pg-1)" '+(p?'':'disabled')+'>Previous</button><button onclick="page(pg+1)" '+(st+10>=found.length?'disabled':'')+'>Next</button>'
}
function openPair(i){let r=found[i];show('viz',q('pairYear').value,r[0],r[1])}
function save(){let a=document.createElement('a'),y=q('pairYear').value;a.href=URL.createObjectURL(new Blob(['a,b,year,first_pmid,papers,'+data[y].models.join(',')+'\n'+found.map(r=>r.join(',')).join('\n')],{type:'text/csv'}));a.download='ranks-'+y+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1500)}
q('find').oninput=search;q('pairYear').onchange=search;q('sort').onchange=search
describeWindows();render();search()
