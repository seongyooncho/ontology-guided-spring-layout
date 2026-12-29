const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync(process.argv[2],'utf8').split('<!-- orbit:start -->')[1].split('<!-- orbit:end -->')[0],drawing={};let raf=null;
for(const [,id] of html.matchAll(/id="demo-(.*?)"/g)){
 assert(!(id in drawing));
 drawing[id]={id,value:100,setAttribute(){},addEventListener(n,fn){this['on'+n]=fn;},getBoundingClientRect(){return {width:630}},setPointerCapture(){}};
}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document:{getElementById(id){assert(drawing[id.slice(5)]);return drawing[id.slice(5)]}},performance:{now:()=>0},requestAnimationFrame(fn){raf=fn;return 1},cancelAnimationFrame(){raf=null},window:{}});
console.log(drawing.delta.textContent,drawing.distance.textContent);
let prev=1;
for(let k=0;k<=100;k++){
 drawing.weight.value=k;drawing.weight.oninput();
 assert(!/undefined|Infinity|NaN/.test(drawing.drawing.innerHTML));
 assert(+drawing.distance.textContent<=prev+.001);
 prev=+drawing.distance.textContent;
}
drawing.off.onclick();assert(+drawing.distance.textContent > .7);
drawing.full.onclick();assert(+drawing.distance.textContent < .5);
drawing.play.onclick();assert.equal(drawing.weight.value,0);
for(let i=0;i<40&&raf;i++)raf(i*100);
assert.equal(drawing.weight.value,100);
drawing.scene.onpointerdown({isPrimary:true,button:0,pointerId:0,clientX:300});drawing.scene.onpointermove({pointerId:0,clientX:660});
drawing.reset.onclick();drawing.scene.onkeydown({key:'ArrowLeft',preventDefault(){}});
console.log('101 weights, off, full, replay, rotate, reset passed');
