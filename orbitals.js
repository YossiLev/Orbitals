// Real hydrogen wavefunctions. r is in Bohr radii, x,y,z are direction cosines.
// Constants independent of position cancel when each distribution is normalized.
const states = {
 '1s': [1,r=>Math.exp(-r),()=>1],
 '2s': [2,r=>(2-r)*Math.exp(-r/2),()=>1],
 '3s': [3,r=>(27-18*r+2*r*r)*Math.exp(-r/3),()=>1]
};
for(const n of [2,3]){
 const radial=n===2?r=>r*Math.exp(-r/2):r=>r*(6-r)*Math.exp(-r/3);
 for(const [i,label] of ['ₓ','ᵧ','ᶻ'].entries())
   states[n+'p'+label]=[n,radial,(...v)=>v[i]];
}
for(const [label,angular] of Object.entries({
 'ₓᵧ':(x,y)=>2*x*y,'ₓᶻ':(x,y,z)=>2*x*z,'ᵧᶻ':(x,y,z)=>2*y*z,
 'ₓ²₋ᵧ²':(x,y)=>x*x-y*y,'ᶻ²':(x,y,z)=>(3*z*z-1)/2
})) states['3d'+label]=[3,r=>r*r*Math.exp(-r/3),angular];

// Complex spherical harmonics with the Condon–Shortley convention.
// Y = A(theta) exp(i m phi), scaled so |A| <= 1 for rejection sampling.
const realKeys=Object.keys(states).sort();
const complexKeys=[];
for(let n=1;n<=3;n++) for(let l=0;l<n;l++){
 const shell=n+'spd'[l];
 const [,R,Y0]=states[shell+['','ᶻ','ᶻ²'][l]];
 for(let m=l;m>=-l;m--){
   const key=shell+(m>0?'+':'')+m;
   function amplitude(x,y,z){
     if(m===0)return Y0(x,y,z);
     const rho2=x*x+y*y;
     if(Math.abs(m)===2)return rho2;
     return -m*Math.sqrt(rho2)*(l===2?2*z:1);
   }
   states[key]=[n,R,amplitude,m];
   complexKeys.push(key);
 }
}

// The direction functions above are peak-scaled. Divide by their RMS
// and by the radial norm before adding amplitudes (common 4π omitted).
const radialStep=0.005, profiles=new Map();
function profile(key){
 if(profiles.has(key))return profiles.get(key);
 const [n,R,Y,m=0]=states[key];
 const cdf=new Float64Array(6000*n);
 let total=0;
 for(let i=0;i<cdf.length;i++){
   const r=(i+.5)*radialStep;
   total+=(r*R(r))**2;
   cdf[i]=total;
 }
 const angularMean=key[1]==='s'?1:key[1]==='p'?(m?2:1)/3:
   Y===states['3dᶻ²'][2]||key==='3d0'?1/5:Math.abs(m)===2?8/15:4/15;
 const norm=1/Math.sqrt(total*radialStep*angularMean);
 const result={R,Y,m,cdf,total,norm};
 profiles.set(key,result);
 return result;
}

function normalize(entries){
 const scale=Math.max(...entries.flatMap(([,a,b])=>[Math.abs(a),Math.abs(b)]));
 if(!scale||!Number.isFinite(scale))return [];
 const length=Math.hypot(...entries.flatMap(([,a,b])=>[a/scale,b/scale]));
 return entries.map(([key,a,b])=>{
   const re=a/scale/length, im=b/scale/length;
   return {key,re,im,weight:re*re+im*im,...profile(key)};
 });
}

// Yield periodically so large mixes can be redrawn or cancelled during edits.
function* sampleCloud(components,mix,points){
 const active=components.filter(c=>c.weight>0);
 if(!active.length)return;
 let written=0,attempts=0;
 while(written<points.length){
   if(++attempts%2048===0)yield written/4;
   // Draw from q = sum |c_j ψ_j|² (also the separated distribution).
   let choice=Math.random(),j=0;
   while(j<active.length-1 && (choice-=active[j].weight)>0)j++;
   const source=active[j], {cdf,total,Y}=source;
   const target=Math.random()*total;
   let lo=0,hi=cdf.length-1;
   while(lo<hi){
     const mid=(lo+hi)>>1;
     if(cdf[mid]<target)lo=mid+1;
     else hi=mid;
   }
   const r=(lo+Math.random())*radialStep;
   let x,y,z,a,phi;
   do {
     z=Math.random()*2-1;
     phi=Math.random()*2*Math.PI;
     const s=Math.sqrt(1-z*z);
     x=s*Math.cos(phi); y=s*Math.sin(phi);
     a=Y(x,y,z);
   } while(Math.random()>=a*a);

   let re=0,im=0,q=0;
   const coherent=mix&&active.length>1;
   for(let k=0;k<(coherent?active.length:1);k++){
     const c=coherent?active[k]:source;
     const amplitude=c.norm*c.R(r)*c.Y(x,y,z);
     const cos=Math.cos(c.m*phi),sin=Math.sin(c.m*phi);
     re+=amplitude*(c.re*cos-c.im*sin);
     im+=amplitude*(c.im*cos+c.re*sin);
     q+=c.weight*amplitude*amplitude;
   }
   // Cauchy–Schwarz bounds |sum c_j ψ_j|² by active.length * q.
   if(coherent && Math.random()*active.length*q>=re*re+im*im)continue;
   points[written++]=r*x;
   points[written++]=r*y;
   points[written++]=r*z;
   points[written++]=Math.atan2(im,re);
 }
 return written/4;
}
