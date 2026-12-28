function model(d,edges,combined=true,subset=null,seed=7){
let rand=()=>((seed=Math.imul(1664525,seed)+1013904223>>>0)/4294967296);
let ps=d.p.filter(p=>!subset||subset.has(p[0])).map(([n,id,...ts])=>({n,id,ts,x:rand()-.5,y:rand()-.5,z:rand()-.5})),by=new Map(ps.map(p=>[p.n,p])),terms=new Map(d.terms.map(t=>[t[0],t])),gs=new Map(),levels=[],links=[],tree=[];
function add(id){if(gs.has(id))return gs.get(id);let [,n,c,...pa]=terms.get(id),parents=pa.map(add),l=Math.max(0,...parents.map(g=>g.l+1)),g={n,id,c,l,parents};gs.set(id,g);(levels[l]??=[]).push(g);parents.forEach(p=>tree.push([p,g]));return g}
if(combined)for(let p of ps)for(let t of p.ts)links.push([p,add(t)]);
// Adjacent greedy switches using incoming edges from the previous layer.
for(let [l,row] of levels.entries()){
function crosses(a,b){let k=0;for(let u of a.parents)for(let v of b.parents)if(u.l===l-1&&v.l===l-1&&u.order>v.order)k++;return k}
for(let j=0;j<row.length;j++){let swap=false;for(let i=1;i<row.length;i++){let a=row[i-1],b=row[i];if(crosses(a,b)>crosses(b,a)){row[i-1]=b;row[i]=a;swap=true}}if(!swap)break}
row.forEach((g,i)=>{g.order=i;g.r=.65*(i+1+1.5)/(row.length+1.5);let a=rand()*Math.PI*2;Object.assign(g,{x:g.r*Math.cos(a),y:l/Math.max(1,levels.length-1)-.5,z:g.r*Math.sin(a)})})}
let go=[...gs.values()],nodes=ps.concat(go),ppi=edges.map(([a,b])=>[by.get(a),by.get(b)]),step=0;
function force(a,b,k,rest=0){let x=b.x-a.x,y=b.y-a.y,z=b.z-a.z,r=Math.max(.0001,Math.sqrt(x*x+y*y+z*z)),w=(rest?k*Math.log(r/rest):-k/(r*r))/r; a.dx+=x*w;a.dy+=y*w;a.dz+=z*w;b.dx-=x*w;b.dy-=y*w;b.dz-=z*w}
function tick(power){
for(let n of nodes)n.dx=n.dy=n.dz=0;
for(let group of [ps,go])for(let i=0;i<group.length;i++)for(let j=0;j<i;j++)force(group[i],group[j],.00054/Math.sqrt(group.length));
for(let [a,b] of ppi)force(a,b,.09,.19);
for(let [a,b] of links)force(a,b,.067*power,.23);
for(let n of nodes){let s=Math.min(.32,.035/Math.max(1e-10,Math.hypot(n.dx,n.dy,n.dz)))/(1+step*.004);
n.x+=s*n.dx;n.z+=s*n.dz;
if(n.c){let f=n.r/Math.max(1e-12,Math.hypot(n.x,n.z));n.x*=f;n.z*=f}
else n.y+=s*n.dy}
step++}
return {nodes,ps,go,by,tree,links,ppi,tick,get steps(){return step},set steps(s){step=s},diam(){let m=0;for(let p of ps)for(let q of ps)m=Math.max(m,len(p,q));return m||1}}}
