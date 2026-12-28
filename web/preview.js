// Project the first 2026 solution. The preview samples the parent links to keep the selected proteins visible.
const preview=q('preview'), pen=preview.getContext('2d')
let angle=.235, grab=null
function diagram(){
 const s=360,cs=Math.cos(angle),sn=Math.sin(angle),tilt=.32
 pen.setTransform(2,0,0,2,0,0);pen.clearRect(0,0,600,415)
 const pts=map.nodes.map(([x,y,z,k])=>{let p=x*cs-z*sn,d=x*sn+z*cs;return [300+p*s,202+s*(-y*Math.cos(tilt)+d*Math.sin(tilt)),d,k]})
 function line(a,b,color,w){
  pen.beginPath();pen.moveTo(a[0],a[1]);pen.lineTo(b[0],b[1]);pen.lineWidth=w;pen.strokeStyle=color;pen.stroke()
 }
 function dot(a,r,c){pen.beginPath();pen.arc(a[0],a[1],r,0,Math.PI*2);pen.fillStyle=c;pen.fill()}
 for(let [y,r] of map.orbits){
  pen.beginPath();pen.ellipse(300,202-y*s*Math.cos(tilt),s*r,s*r*Math.sin(tilt),0,0,Math.PI*2)
  pen.lineWidth=.85;pen.strokeStyle='#93d5df4a';pen.stroke()
 }
 const colors={C:'#94bfff',P:'#fb9d81',F:'#d4a6ff'}
 for(let [i,j] of map.tree)line(pts[i],pts[j],colors[pts[j][3]]+'40',.75)
 for(let [i,j] of map.edges)line(pts[i],pts[j],'#83e4c831',.8)
 for(let [i,j] of map.focus)line(pts[i],pts[j],colors[pts[j][3]]+'9c',1.2)
 for(let [i,p] of pts.entries())if(i>=140)dot(p,1.3+p[2]*.8,colors[p[3]]+'bd')
 for(let p of pts.slice(0,140).sort((a,b)=>a[2]-b[2])){
  const r=2.5+p[2]*3
  pen.fillStyle='#11353b';pen.fillRect(p[0]-r-1,p[1]-r-1,r*2+2,r*2+2)
  pen.fillStyle='#84e7c5';pen.fillRect(p[0]-r,p[1]-r,2*r,2*r)
 }
 let [a,b]=map.selected.map(i=>pts[i])
 pen.setLineDash([5,4]);line(a,b,'#ffe097',2.5);pen.setLineDash([])
 for(let [p,t,d] of [[a,'RPN10',1],[b,'RPT3',-1]]){
  const x=d===1?501:99,y=d===1?100:317
  line(p,[x-29*d,y],'#ffdc8d',1.2);dot(p,10,'#ffc9514d');dot(p,6,'#ffdd8c')
  pen.font='600 16px system-ui';pen.fillStyle='#ffe6a8';pen.textAlign=d===1?'left':'right';pen.fillText(t,x-23*d,y+5)
 }
}
preview.onpointerdown=e=>{grab=[e.clientX,angle];preview.setPointerCapture(e.pointerId)}
preview.onpointermove=e=>{if(grab){angle=grab[1]+(e.clientX-grab[0])*.012;diagram()}}
preview.onpointerup=preview.onpointercancel=()=>{grab=null}
preview.onkeydown=e=>{if(['ArrowLeft','ArrowRight'].includes(e.key)){e.preventDefault();angle+=e.key==='ArrowLeft'?-.2:.2;diagram()}}
diagram()
