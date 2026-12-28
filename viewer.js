const $=id=>document.getElementById(id);
const canvas=$('space'), gl=canvas.getContext('webgl',{alpha:true});
if(!gl){
 $('title').textContent='Enable WebGL to view orbitals';
 throw Error('WebGL unavailable');
}
const program=gl.createProgram();
function shader(type,source){
 const s=gl.createShader(type);
 gl.shaderSource(s,source);
 gl.compileShader(s);
 if(!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(s));
 gl.attachShader(program,s);
}
shader(gl.VERTEX_SHADER,`
attribute vec4 point;
attribute vec4 shells12;
attribute vec2 shell3;
uniform vec2 rotations[3];
vec2 rotatePhase(vec2 z,vec2 factor){
 return vec2(z.x*factor.x-z.y*factor.y,z.x*factor.y+z.y*factor.x);
}
uniform mat3 rotation;
uniform vec3 normal;
uniform vec2 scale;
uniform float offset,epsilon,size,phase;
varying vec3 color;
void main(){
 vec2 psi=rotatePhase(shells12.xy,rotations[0])
         +rotatePhase(shells12.zw,rotations[1])
         +rotatePhase(shell3,rotations[2]);
 vec3 p=rotation*point.xyz;
 gl_Position=vec4(p.xy*scale,-p.z/200.,1.);
 float distanceToPlane=dot(normal,point.xyz)-offset;
 if(epsilon>0. ? abs(distanceToPlane)>=epsilon : distanceToPlane<=0.) gl_Position.x=2.;
 if(dot(psi,psi)<=point.w) gl_Position.x=2.;
 gl_PointSize=size;
 color=vec3(.23,.91,.88);
 if(phase>1.5){
   vec3 hue=fract(atan(psi.y,psi.x)/6.28318530718+vec3(0.,2./3.,1./3.));
   color=.2+.8*clamp(abs(hue*6.-3.)-1.,0.,1.);
 }else if(phase>.5 && psi.x<0.) color=vec3(.69,.49,1.);
}`);
shader(gl.FRAGMENT_SHADER,`
precision mediump float;
varying vec3 color;
void main(){
 vec2 q=2.*gl_PointCoord-1.;
 float r=dot(q,q);
 if(r>1.) discard;
 float light=max(0.,dot(vec3(q,sqrt(1.-r)),vec3(-.4,-.4,.82)));
 gl_FragColor=vec4(color*(.55+.55*light)+.18*pow(light,10.),.88*(1.-smoothstep(.55,1.,r)));
}`);
gl.linkProgram(program);
if(!gl.getProgramParameter(program,gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(program));
gl.useProgram(program);
gl.enable(gl.BLEND);
gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
const uniform=name=>gl.getUniformLocation(program,name);
const u=Object.fromEntries(['rotation','normal','offset','epsilon','size','scale','phase'].map(k=>[k,uniform(k)]));
const rotationsUniform=uniform('rotations[0]');
gl.bindBuffer(gl.ARRAY_BUFFER,gl.createBuffer());
// Position, rejection threshold, and three complex shell amplitudes.
const stride=10;
for(const [name,length,start] of [['point',4,0],['shells12',4,4],['shell3',2,8]]){
 const attr=gl.getAttribLocation(program,name);
 gl.enableVertexAttribArray(attr);
 gl.vertexAttribPointer(attr,length,gl.FLOAT,false,stride*4,start*4);
}

let elapsed=0,started=null;
function waveTime(now){
 return elapsed+(started===null?0:(now-started)/1000);
}
function pauseWave(){
 elapsed=waveTime(performance.now())%3;
 started=null;
 $('wavePlay').textContent='▶ Play';
}
$('wavePlay').onclick=()=>{
 if(started!==null)return pauseWave();
 started=performance.now();
 $('wavePlay').textContent='Ⅱ Pause';
};
$('waveReset').onclick=()=>{pauseWave();elapsed=0};

const picker=$('orbital'),cut=$('cut'),density=$('density'),offset=$('offset');
let complex=false;
const selections=[['2pₓ'],['2p+1']];
function setBasis(next){
 if(picker.value)selections[+complex]=[picker.value,...extras];
 complex=next;
 $('waveTime').hidden=!complex;
 if(!complex)pauseWave();
 $('real').setAttribute('aria-pressed',!complex);
 $('complex').setAttribute('aria-pressed',complex);
 picker.replaceChildren();
 for(const key of complex?complexKeys:realKeys){
   const label=complex?key+'   (n='+key[0]+', ℓ='+'spd'.indexOf(key[1])+', m='+key.slice(2)+')':key;
   picker.add(new Option(label,key));
 }
 [picker.value,...extras]=selections[+complex];
 rebuild();
}
$('real').onclick=()=>setBasis(false);
$('complex').onclick=()=>setBasis(true);
for(let i=1;i<=3;i++) for(const sign of [1,-1])
 cut.add(new Option('xyz'[i-1]+(sign>0?' > ':' < ')+'0',i*sign));
const sliceHalfWidth=0.1; // Half-width in Bohr radii
for(const name of 'xyz') cut.add(new Option(name+' = 0',name));
let extras=[],radius,count,yaw,pitch,zoom,playing=!matchMedia('(prefers-reduced-motion: reduce)').matches;
let mix=false, generation=0;
const coefficients=new Map();
function coefficientRow(key){
 const row=document.createElement('div');
 row.className='coefficient';
 if(!coefficients.has(key))coefficients.set(key,[1,0]);
 const values=coefficients.get(key);
 for(const i of complex?[0,1]:[0]){
   const field=document.createElement('input');
   field.type='number';
   field.step='any';
   field.value=values[i];
   field.ariaLabel=key+(i?' imaginary':' real')+' coefficient';
   field.oninput=()=>{
     values[i]=field.valueAsNumber;
     updateCloud();
   };
   row.append(complex?(i?'Im':'Re'):'c',field);
 }
 const share=document.createElement('output');
 share.ariaLabel=key+' normalized weight';
 row.append(share);
 return row;
}
function setMix(next){
 mix=next;
 $('mix').setAttribute('aria-pressed',mix);
 $('separated').setAttribute('aria-pressed',!mix);
 updateCloud();
 describe();
}
$('mix').onclick=()=>setMix(true);
$('separated').onclick=()=>setMix(false);

let centerAt=null;
const marker=$('centerDot');
function drawCenter(rotations,m,scale,w,h){
 if(!centerAt)return;
 const [x,y,z]=centerAt(rotations);
 const dx=(m[0]*x+m[3]*y+m[6]*z)*scale/2;
 const dy=-(m[1]*x+m[4]*y+m[7]*z)*scale/2;
 // At high zoom, point toward the offscreen mean from the viewport edge.
 const limit=Math.max(1,Math.abs(dx)/Math.max(1,w/2-24),Math.abs(dy)/Math.max(1,h/2-24));
 marker.style.transform='translate('+(w/2+dx/limit)+'px,'+(h/2+dy/limit)+'px) rotate('+Math.atan2(dy,dx)+'rad)';
 marker.classList.toggle('offscreen',limit>1);
}
function updateCloud(){
 const id=++generation;
 const keys=[picker.value,...extras];
 const entries=keys.map(key=>[key,...coefficients.get(key)]);
 const components=normalize(entries);
 document.querySelectorAll('.coefficient output').forEach((out,i)=>{
   out.textContent=components.length?Number((100*components[i].weight).toFixed(2))+'%':'—';
 });
 count=0;
 centerAt=null;
 marker.hidden=!mix||!components.length;
 if(!components.length){
   $('weights').textContent=entries.some(([,a,b])=>!Number.isFinite(a)||!Number.isFinite(b))?
     'Complete each coefficient. Use 0 for an unused part.':'Enter at least one nonzero coefficient.';
   return;
 }
 $('weights').textContent=mix?'|Σ cⱼ ψⱼ|² · Amplitudes interfere. Percentages show normalized |cⱼ|².':
   'Σ |cⱼ ψⱼ|² · Each orbital’s share of dots follows its normalized |cⱼ|².';
 const active=components.filter(c=>c.weight>0);
 if(mix)centerAt=probabilityCenter(active);
 radius=[0,5,12,23][Math.max(...active.map(c=>states[c.key][0]))];
 const varying=complex&&mix&&new Set(active.map(c=>c.n)).size>1;
 const data=new Float32Array(stride*density.value*(varying?active.length:1));
 const sampler=sampleCloud(components,mix,data,true,complex);
 gl.bufferData(gl.ARRAY_BUFFER,data.byteLength,gl.DYNAMIC_DRAW);
 function drawBatch(){
   if(id!==generation)return;
   const start=performance.now();
   let batch;
   do {batch=sampler.next()}while(!batch.done && performance.now()-start<12);
   gl.bufferSubData(gl.ARRAY_BUFFER,count*stride*4,data.subarray(count*stride,batch.value*stride));
   count=batch.value;
   if(!batch.done)requestAnimationFrame(drawBatch);
 }
 drawBatch();
}
function describe(){
 const visible=$('phase').checked;
 $('phaseLabel').textContent=complex?'Show complex phase':'Show wavefunction sign';
 $('legend').innerHTML=!visible?'<i></i> Probability density':complex?
   '<div class="wheel"><span>π/2</span><span>π</span><strong>arg ψ</strong><span>0</span><span>−π/2</span></div>':
   '<i></i> Positive ψ <i></i> Negative ψ';
 const explanation=complex&&mix&&extras.length?'Hue shows the phase of the summed wavefunction. ':complex?
   'Hue shows the phase of ψ. Around the z axis, phase winds m times per turn. A negative m reverses the direction. ':
   'Colors show the sign of ψ. Both signs give positive probability. ';
 $('note').textContent=(mix?'The white dot marks the mean position of the full cloud. ':'')+(visible?explanation:'')+
 (extras.length?'Coefficients are normalized automatically.':'');
}
function rebuild(){
 const keys=[picker.value,...extras];
 $('primary').replaceChildren(coefficientRow(picker.value));
 $('title').textContent=keys.length>3?keys.length+' orbitals':keys.join(' · ');
 $('amount').textContent=Number(density.value).toLocaleString();
 $('extras').replaceChildren();
 extras.forEach(k=>{
   const row=document.createElement('div'),remove=document.createElement('button');
   remove.textContent='×';remove.ariaLabel='Remove '+k;
   remove.onclick=()=>{extras=extras.filter(v=>v!==k);rebuild()};
   const select=document.createElement('select');
   select.ariaLabel='Overlay orbital';
   for(const option of picker.options){
     if(option.value===k||!keys.includes(option.value))select.add(new Option(option.text,option.value));
   }
   select.value=k;
   select.onchange=()=>{extras[extras.indexOf(k)]=select.value;rebuild()};
   row.append(select,remove,coefficientRow(k));$('extras').append(row);
 });
 $('add').disabled=keys.length===picker.length;
 updateCloud();
 describe();
}
picker.onchange=()=>{extras=extras.filter(k=>k!==picker.value);rebuild()};
$('add').onclick=()=>{
 const next=[...picker.options].map(o=>o.value).filter(k=>k!==picker.value&&!extras.includes(k));
 extras.push(next.find(k=>k.slice(0,2)===picker.value.slice(0,2))||next[0]);
 rebuild();
};
$('phase').onchange=describe;
density.oninput=()=>$('amount').textContent=Number(density.value).toLocaleString();
density.onchange=rebuild;
cut.onchange=()=>{offset.value=0;$('offsetBox').hidden=+cut.value===0};
function reset(){yaw=.65;pitch=.39;zoom=1}
function spin(on){playing=on;$('play').textContent=on?'Ⅱ   Pause rotation':'▶   Rotate view'}
$('reset').onclick=reset;
$('play').onclick=()=>spin(!playing);
function magnify(f){zoom=Math.max(.25,Math.min(10,zoom*f))}
$('plus').onclick=()=>magnify(1.25);
$('minus').onclick=()=>magnify(.8);
canvas.onwheel=e=>{e.preventDefault();magnify(Math.exp(-e.deltaY*.0015))};
const pointers=new Map();
canvas.onpointerdown=e=>{
 canvas.setPointerCapture(e.pointerId);pointers.set(e.pointerId,e);spin(false);
};
canvas.onpointerup=canvas.onpointercancel=e=>pointers.delete(e.pointerId);
canvas.onpointermove=e=>{
 const prev=pointers.get(e.pointerId);
 if(!prev)return;
 pointers.set(e.pointerId,e);
 if(pointers.size===1){
   yaw+=(e.clientX-prev.clientX)*.009;pitch+=(e.clientY-prev.clientY)*.009;
 }else{
   const other=[...pointers.values()].find(v=>v!==e);
   const dist=v=>Math.hypot(v.clientX-other.clientX,v.clientY-other.clientY);
   magnify((dist(e)+1)/(dist(prev)+1));
 }
};
const ctx=$('axes').getContext('2d');
function axes(m){
 ctx.clearRect(0,0,200,200);
 if(!$('showAxes').checked)return;
 ctx.font='bold 24px system-ui';ctx.textAlign='center';
 ['x','y','z'].forEach((k,i)=>{
   const x=m[i*3],y=-m[i*3+1];
   ctx.strokeStyle=ctx.fillStyle=['#ff938d','#66e4d5','#a8afff'][i];
   ctx.lineWidth=3;ctx.beginPath();ctx.moveTo(100,100);
   ctx.lineTo(100+65*x,100+65*y);ctx.stroke();
   ctx.fillText(k,100+84*x,108+84*y);
 });
}
let last=0;
function render(t){
 if(playing)yaw+=Math.min(60,t-last)*.00029;
 last=t;
 const d=Math.min(devicePixelRatio,2),w=Math.round(canvas.clientWidth*d),h=Math.round(canvas.clientHeight*d);
 if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h;gl.viewport(0,0,w,h)}
 const c=Math.cos(yaw),s=Math.sin(yaw),a=Math.cos(pitch),b=Math.sin(pitch);
 const m=[c,-b*s,a*s, -s,-b*c,a*c, 0,a,b];
 axes(m);
 const slice=cut.value.match(/^[xyz]$/)!==null;
 const axis=slice?'xyz'.indexOf(cut.value)+1:+cut.value;
 const normal=[0,0,0],position=radius*offset.value/100;
 if(axis){
   normal[Math.abs(axis)-1]=Math.sign(axis);
   $('plane').textContent=slice?
     cut.value+' = '+position.toFixed(2)+' ± '+sliceHalfWidth+' a₀':
     'xyz'[Math.abs(axis)-1]+(axis>0?' > ':' < ')+position.toFixed(2)+' a₀';
 }
 gl.clear(gl.COLOR_BUFFER_BIT);
 gl.uniform3fv(u.normal,normal);
 gl.uniform1f(u.epsilon,slice?sliceHalfWidth:0);
 gl.uniform1f(u.offset,axis?position*Math.sign(axis):-1);
 gl.uniformMatrix3fv(u.rotation,false,m);
 const scale=Math.min(w,h)*zoom/radius;
 gl.uniform2f(u.scale,scale/w,scale/h);
 gl.uniform1f(u.size,d*Math.max(1.7,Math.min(4,Math.min(w,h)/d/300))*Math.sqrt(zoom));
 gl.uniform1f(u.phase,$('phase').checked?(complex?2:1):0);
 const rotations=shellRotations(complex?waveTime(performance.now()):0);
 gl.uniform2fv(rotationsUniform,rotations);
 drawCenter(rotations,m,scale/d,w/d,h/d);
 gl.drawArrays(gl.POINTS,0,count);
 requestAnimationFrame(render);
}
reset();spin(playing);setBasis(false);requestAnimationFrame(render);
