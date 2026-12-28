// Run with node orbitals.test.cjs
const assert=require('node:assert/strict');
const vm=require('node:vm');
const fs=require('node:fs');
let seed=7;
const math=Object.create(Math);
math.random=()=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)/2**32);
const {normalize,sampleCloud,shellRotations,probabilityCenter}=vm.runInNewContext(
 fs.readFileSync(__dirname+'/orbitals.js','utf8')+'\n;({normalize,sampleCloud,shellRotations,probabilityCenter})',{Math:math}
);
assert.equal(normalize([['1s',0,0]]).length,0);
assert.ok(Math.abs(normalize([['1s0',3,4],['2s0',5,0]])[0].weight-.5)<1e-10);
function check(entries,mix,measure,expected){
 const n=30000,data=new Float32Array(n*4);
 const it=sampleCloud(normalize(entries),mix,data);
 while(!it.next().done){}
 let sum=0;
 for(let i=0;i<data.length;i+=4)sum+=measure(data[i],data[i+1],data[i+2],data[i+3]);
 assert.ok(Math.abs(sum/n-expected)<.018,entries+' got '+sum/n+' expected '+expected);
}
const xx=(x,y,z)=>x*x/(x*x+y*y+z*z);
const xy=(x,y,z)=>x*y/(x*x+y*y+z*z);
check([['2pₓ',2,0],['2pᵧ',1,0]],false,xx,.52);
check([['2pₓ',1,0],['2pᵧ',-1,0]],true,xy,-.2);
check([['2p+1',1,0],['2p-1',1,0]],true,xx,.2);
check([['2p+1',1,0],['2p-1',0,1]],true,xy,-.2);
check([['1s0',0,-1]],true,(x,y,z,t)=>Math.sin(t),-1);
check([['2s',1,0],['2pᶻ',1,0]],true,(x,y,z)=>z/3,-1);
console.log('Superposition checks passed');

for(let n=1;n<=3;n++){
 const i=2*n-2;
 const quarter=shellRotations(3/(4*n*n));
 assert.ok(Math.abs(quarter[i])<1e-6 && quarter[i+1]===-1);
 assert.ok(Math.abs(shellRotations(3/(n*n))[i]-1)<1e-6);
}
// Mirror the shader's complex multiplication and rejection test.
// The 1s/2p0 mixture has <z> = 256 cos(2πt)/(243√2) in Bohr radii.
const pair=normalize([['1s0',1,0],['2p0',1,0]]);
for(const mixed of [false,true]){
 const target=40000;
 const data=new Float32Array(10*target*(mixed?2:1));
 const it=sampleCloud(pair,mixed,data,true);
 let batch;
 do {batch=it.next()}while(!batch.done);
 for(const time of [0,.25,.5,3]){
   const rot=shellRotations(time);
   let z=0,count=0;
   for(let i=0;i<batch.value*10;i+=10){
     let re=0,im=0;
     for(let j=0;j<6;j+=2){
       const a=data[i+4+j],b=data[i+5+j];
       re+=a*rot[j]-b*rot[j+1];
       im+=a*rot[j+1]+b*rot[j];
     }
     if(re*re+im*im>data[i+3]){z+=data[i+2];count++}
   }
   const expected=mixed?256*Math.cos(2*Math.PI*time)/(243*Math.SQRT2):0;
   assert.ok(Math.abs(count/target-1)<.02);
   assert.ok(Math.abs(z/count-expected)<.06);
 }
}
console.log('Shell timing and interference checks passed');

function checkCenter(entries,t,expected){
 const center=probabilityCenter(normalize(entries))(shellRotations(t));
 for(let i=0;i<3;i++)assert.ok(Math.abs(center[i]-expected[i])<1e-6,center+' vs '+expected);
}
const dipole=256/(243*Math.SQRT2);
for(const t of [0,.25,.5,1]){
 checkCenter([['1s0',1,0],['2p0',1,0]],t,[0,0,dipole*Math.cos(2*Math.PI*t)]);
 checkCenter([['2s',1,0],['2pₓ',1,0]],t,[-3,0,0]);
 checkCenter([['2p+1',1,0],['3p0',1,1]],t,[0,0,0]);
}
checkCenter([['1s0',1,0],['2p+1',0,1]],0,[0,dipole/Math.SQRT2,0]);
console.log('Probability center checks passed');
