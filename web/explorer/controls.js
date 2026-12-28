let data,modelNow,combined=true,omitted='',running=true,yaw=.3,pitch=.32,zoom=1,drag=null,pick=0,rows=[],generation=0,dirty=true;
const ctx=$('cv').getContext('2d'),col={C:'#90baff',P:'#ff9b79',F:'#d4a3fb'},pair=()=>[$('a').value,$('b').value],buttons=['a','b'];
function pause(b){running=!b;$('play').textContent=b?'Resume':'Pause'}
function invalidate(){generation++;rows=[];$('csv').disabled=true;$('test').disabled=false;$('result').textContent='Place two disjoint interactions and compare the four remaining pairs. This uses the selected layout and all dataset links, including any removed from the view.'}
function labelStrength(){
 const weight=combined?Number($('power').value):0
 const pct=Number((100*weight).toFixed(1))+'%'
 $('val').textContent=pct
 $('power').setAttribute('aria-valuetext',pct)
 $('coefficient').textContent='GO coefficient '+Number((.067*weight).toFixed(7))+' · PPI coefficient 0.09'
}
function setStrength(weight){
 combined=true
 $('power').value=weight
 invalidate()
 build()
}
function build(){
labelStrength()
let e=data.e.filter(([a,b])=>key(a,b)!==omitted);modelNow=model(data,e,combined);dirty=true;pause(false);
$('meta').textContent=modelNow.ps.length+' proteins · '+e.length+' interactions · '+modelNow.go.length+' GO terms';
for(let i=0;i<(modelNow.nodes.length>100?3:6);i++)modelNow.tick(+$('power').value);
$('go').classList.toggle('on',combined);$('base').classList.toggle('on',!combined);$('power').disabled=!combined;updatePair()}
function reset(){omitted='';invalidate();build()}
function install(d){validate(d);data=d;pick=0;$('source').textContent=d.title||'Imported network';$('note').textContent=d.note||'No source supplied.';$('msg').textContent=d===sample?'Selected PPIs with simplified GO assignments.':d===archive?'':'Check the origin of this imported dataset.';
$('dataset').value=d===archive?archive.title.slice(-4):d===sample?'sample':'custom';$('tip').hidden=true;
for(let id of buttons)$(id).replaceChildren(...d.p.map(p=>new Option(p[0],p[0])));
$('a').value=d===archive?'RPN10':d===sample?'RPT5':d.e[0][0];$('b').value=d===archive?'RPT3':d===sample?'RPN10':d.e[0][1];zoom=1;yaw=.3;pitch=.32;reset()}
function updatePair(){let [a,b]=pair(),e=data.e.find(([i,j])=>key(i,j)===key(a,b));
$('hide').disabled=!omitted&&!e;$('hide').textContent=omitted?'Restore removed link':'Remove link and rerun';
$('info').textContent=omitted===key(a,b)?'Link excluded from this layout':a===b?'Same protein':e?'Recorded interaction'+(e[2]?' · '+e[2]+(e[2]===1?' record':' records'):''):'No interaction recorded in this dataset';
$('pair').replaceChildren(...[a,b].map(n=>{let link=document.createElement('a'),id=modelNow.by.get(n).id;link.textContent=n+' · '+id+' ↗';link.href=/^Y[A-P][LR]\d{3}[WC](-\w+)?$/i.test(id)?'https://www.yeastgenome.org/locus/'+encodeURIComponent(id):'https://www.uniprot.org/uniprotkb/'+encodeURIComponent(id)+'/entry';link.target='_blank';link.rel='noopener';return link}));dirty=true}
function draw(){
let m=modelNow,c=$('cv'),w=c.clientWidth,h=c.clientHeight,D=Math.min(2,devicePixelRatio||1);if(c.width!==Math.round(w*D)||c.height!==Math.round(h*D)){c.width=Math.round(w*D);c.height=Math.round(h*D)}
ctx.setTransform(D,0,0,D,0,0);ctx.clearRect(0,0,w,h);
let dense=m.nodes.length>100;
let scale=.49*Math.min(w,h-72)*zoom/Math.max(.85,...m.nodes.map(g=>Math.hypot(g.x,g.y,g.z))),[A,B]=pair().map(n=>m.by.get(n));
let direct=new Set([...A.ts,...B.ts]);
function project(p){let x=p.x*Math.cos(yaw)-p.z*Math.sin(yaw),z=p.x*Math.sin(yaw)+p.z*Math.cos(yaw);p.X=w/2+x*scale;p.Y=h/2+(-p.y*Math.cos(pitch)+z*Math.sin(pitch))*scale;p.Z=z*Math.cos(pitch)+p.y*Math.sin(pitch);return p}
m.nodes.forEach(project);
function line(a,b,color,size=1){ctx.beginPath();ctx.moveTo(a.X,a.Y);ctx.lineTo(b.X,b.Y);ctx.strokeStyle=color;ctx.lineWidth=size;ctx.stroke()}
if($('orbit').checked)for(let g of m.go){if(dense&&!direct.has(g.id)&&g.order%8)continue;ctx.beginPath();ctx.ellipse(w/2,h/2-g.y*scale*Math.cos(pitch),scale*g.r,Math.abs(scale*g.r*Math.sin(pitch)),0,0,7);ctx.strokeStyle=col[g.c]+'30';ctx.lineWidth=.9;ctx.stroke()}
for(let [a,b] of m.tree)line(a,b,col[b.c]+(dense?'32':'75'),dense?.75:1.3);
if($('ann').checked)for(let [a,b] of m.links)line(a,b,col[b.c]+([A,B].includes(a)?'ed':dense?'19':'36'));
for(let [a,b] of m.ppi)line(a,b,dense?([a,b].some(p=>p===A||p===B)?'#78ead0c8':'#78ead036'):'#78ead08c',dense?1:1.5);
ctx.setLineDash([4,4]);line(A,B,'#ffe596',2.6);ctx.setLineDash([]);
let used=[];for(let n of [...m.nodes].sort((a,b)=>Number(a===A||a===B)-Number(b===A||b===B)||a.Z-b.Z)){
let selected=n===A||n===B,x=n.X,y=n.Y;
ctx.fillStyle=n.c?col[n.c]:selected?'#ffe596':'#79ebcc';ctx.strokeStyle='#071320';ctx.lineWidth=1.4;
ctx.beginPath();if(n.c){if(dense&&!direct.has(n.id)){ctx.fillStyle=col[n.c]+'a0';ctx.lineWidth=.4}ctx.arc(x,y,dense?(direct.has(n.id)?3.4:2):5,0,7)}else {let size=dense&&!selected?3.5:4.5;ctx.rect(x-size,y-size,2*size,2*size)}ctx.fill();ctx.stroke();
if(selected){ctx.beginPath();ctx.arc(x,y,10,0,7);ctx.strokeStyle='#ffe596';ctx.stroke()}}
if($('names').checked)for(let n of [...new Set([A,B,...m.ps,...m.go])]){
let selected=n===A||n===B,x=n.X+9,y=n.Y-7,t=n.n;
if(dense&&!selected&&((n.c&&!direct.has(n.id)&&zoom<2)||(used.length>28*zoom&&zoom<1.5)))continue;
ctx.font=(selected?'bold 13':'11')+'px system-ui';let tw=ctx.measureText(t).width,end=x+tw;
if(selected){if(end>w-8)x=n.X-9-tw;if(used.some(([u,v,z])=>Math.abs(v-y)<16&&end>u&&z>x))y+=25;end=x+tw}
else if(x<3||end>w-4||y<78||y>h-63)continue;
if(!selected&&used.some(([a,b,c])=>Math.abs(b-y)<14&&end>a&&c>x))continue;
used.push([x,y,end]);ctx.strokeStyle='#0b1726';ctx.lineWidth=3;ctx.strokeText(t,x,y);ctx.fillStyle=selected?'#ffe596':col[n.c]||'#d3f5f0';ctx.fillText(t,x,y)}
$('dist').textContent=(len(A,B)/m.diam()).toFixed(4);$('iter').textContent='Step '+m.steps+' · Dashed line marks the selected pair'+(omitted?' · Removed '+JSON.parse(omitted).join(' – '):'');$('bar').style.width=((m.steps-1)%600+1)/6+'%'}
function frame(){if(running){for(let i=0;i<(modelNow.nodes.length>100?1:3);i++)modelNow.tick(+$('power').value);if(modelNow.steps>=600&&modelNow.steps%600===0)pause(true);dirty=true}
if($('spin').checked&&!drag){yaw+=.003;dirty=true}if(dirty){draw();dirty=false}requestAnimationFrame(frame)}
$('cv').onpointerdown=e=>{drag=[e.clientX,e.clientY,yaw,pitch];$('cv').setPointerCapture(e.pointerId)};
function near(e){let best=121,hit=null;for(let n of modelNow.nodes){let d=(e.offsetX-n.X)**2+(e.offsetY-n.Y)**2;if(d<best){best=d;hit=n}}return hit}
$('cv').onpointermove=e=>{let n=near(e),t=$('tip');t.hidden=!n||!!drag;if(!t.hidden){t.textContent=n.n+' · '+(n.c?'GO:':'')+n.id;t.style.left=Math.max(0,Math.min(e.offsetX+12,$('cv').clientWidth-250))+'px';t.style.top=e.offsetY+12+'px'}
if(drag){yaw=drag[2]+(e.clientX-drag[0])*.009;pitch=drag[3]+(e.clientY-drag[1])*.009;dirty=true}};
$('cv').onpointerup=e=>{let n=near(e);if(drag&&n&&!n.c&&Math.hypot(e.clientX-drag[0],e.clientY-drag[1])<5){$(buttons[pick++%2]).value=n.n;updatePair()}drag=null};
$('cv').onpointercancel=()=>drag=null;$('cv').onpointerleave=()=>$('tip').hidden=true;
$('cv').onwheel=e=>{e.preventDefault();zoom=Math.min(5,Math.max(.45,zoom*Math.exp(-e.deltaY*.001)));dirty=true};
$('home').onclick=()=>{yaw=.3;pitch=.32;zoom=1;dirty=true};
for(let id of ['orbit','ann','names'])$(id).onchange=()=>dirty=true;
for(let id of buttons)$(id).onchange=updatePair;
$('power').oninput=()=>setStrength($('power').value)
$('goLight').onclick=()=>setStrength(.1)
$('goFull').onclick=()=>setStrength(1)
$('go').onclick=()=>{combined=true;reset()};$('base').onclick=()=>{combined=false;reset()};
$('play').onclick=()=>pause(running);$('reset').onclick=reset;
$('hide').onclick=()=>{omitted=omitted?'':key(...pair());build()};
function download(file,txt){let a=document.createElement('a');a.href=URL.createObjectURL(new Blob([txt],{type:'text/plain;charset=utf-8'}));a.download=file;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000)}
$('exportData').onclick=()=>download('network.json',JSON.stringify(data,null,2));
$('save').onclick=()=>download('coordinates.csv','id,kind,x,y,z,radius\n'+modelNow.nodes.map(n=>[n.c?'GO:'+n.id:n.id,n.c||'protein',n.x,n.y,n.z,n.r??''].join(',')).join('\n'));
function pickYear(y,a,b){
 archive=snapshots[y];combined=archive.weight>0;$('power').value=archive.weight||1;install(archive)
 if(a&&b&&modelNow.by.has(a)&&modelNow.by.has(b)){$('a').value=a;$('b').value=b;updatePair()}
 let coords=coordinates[y]
 modelNow.nodes.forEach((n,i)=>{n.x=coords[3*i];n.y=coords[3*i+1];n.z=coords[3*i+2]})
 modelNow.steps=600;pause(true);dirty=true
}
$('dataset').onchange=()=>{let y=$('dataset').value;if(y==='sample')install(sample);else pickYear(y,...pair())}
window.addEventListener('message',e=>{
 if(e.source!==parent||!Array.isArray(e.data))return
 let [y,a,b]=e.data
 if(y==='stop'){pause(true);$('spin').checked=false}
 else if(snapshots[y])pickYear(y,a,b)
 else dirty=true
})

$('orig').onclick=()=>pickYear(2026);$('load').onclick=()=>$('file').click();
$('file').onchange=async e=>{try{install(JSON.parse(await e.target.files[0].text()))}catch(err){$('msg').textContent='Import failed · '+err.message}e.target.value=''};
function trials(d){
let out=[],count=0,seed=3,rand=()=>((seed=Math.imul(seed,1664525)+1013904223>>>0)/4294967296);
for(let i=0;i<d.e.length;i++)for(let j=i+1;j<d.e.length;j++){
let a=d.e[i],b=d.e[j];if(a[0]===b[0]||a[0]===b[1]||a[1]===b[0]||a[1]===b[1])continue;
let slot=count<120?count:Math.floor(rand()*(count+1));count++;if(slot<120)out[slot]=[a,b]
}
for(let i=out.length-1;i>0;i--){let j=Math.floor(rand()*(i+1));[out[i],out[j]]=[out[j],out[i]]}return out}
function trial(d,[a,b],known,i,useGO,k){
let ns=new Set([...a.slice(0,2),...b.slice(0,2)]),m=model(d,[a,b],useGO,ns,19+i);
for(let s=0;s<180;s++)m.tick(k);
let out=[],diam=m.diam();for(let x of a.slice(0,2))for(let y of b.slice(0,2))out.push([i,...ns,x,y,+known.has(key(x,y)),len(m.by.get(x),m.by.get(y))/diam]);return out}
$('test').onclick=()=>{invalidate();let tok=generation,t=trials(data),i=0,known=new Set(data.e.map(([a,b])=>key(a,b)));$('test').disabled=true;
function run(){if(tok!==generation)return;if(i<t.length){rows.push(...trial(data,t[i],known,i,combined,+$('power').value));$('result').textContent=(++i)+' / '+t.length+' layouts computed';setTimeout(run,0);return}
$('test').disabled=false;$('csv').disabled=!rows.length;
$('result').textContent=t.length?[1,0].map(c=>{let v=rows.filter(r=>r[7]===c);return (c?'Recorded':'Unrecorded')+' '+v.length+' pairs · mean '+(v.length?(v.reduce((s,r)=>s+r[8],0)/v.length).toFixed(4):'—')}).join(' / ')+' (includes repeats)':'No disjoint interactions in this network.'}run()};
$('csv').onclick=()=>download('trials.csv','id,p1,p2,p3,p4,a,b,recorded,distance\n'+rows.map(r=>r.join(',')).join('\n'));
window.onresize=()=>dirty=true;pickYear(2026);frame();
