// Run with node orbitals.test.cjs
const assert=require('node:assert/strict');
const vm=require('node:vm');
const fs=require('node:fs');
let seed=7;
const math=Object.create(Math);
math.random=()=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)/2**32);
const {normalize,sampleCloud}=vm.runInNewContext(
 fs.readFileSync(__dirname+'/orbitals.js','utf8')+'\n;({normalize,sampleCloud})',{Math:math}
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
