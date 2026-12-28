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
 const result={n,R,Y,m,cdf,total,norm};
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

// Display time in seconds. Each shell rotates by exp(-i 2π n² t / 3).
function shellRotations(seconds){
 const rotations=new Float32Array(6);
 for(let n=1;n<=3;n++){
   const angle=-2*Math.PI*n*n*(seconds%3)/3;
   rotations[2*n-2]=Math.cos(angle);
   rotations[2*n-1]=Math.sin(angle);
 }
 return rotations;
}

// Yield periodically so large mixes can be redrawn or cancelled during edits.
function* sampleCloud(components,mix,points,animated=false,evolve=true){
 const active=components.filter(c=>c.weight>0);
 if(!active.length)return;
 const coherent=mix&&active.length>1;
 const varying=animated&&evolve&&coherent&&new Set(active.map(c=>c.n)).size>1;
 const shells=new Float64Array(6);
 // Each proposal has mean acceptance 1/K at any time. Keep the same
 // random threshold across frames so only changing interference moves nodes.
 const limit=varying?points.length/10:Infinity;
 let written=0,attempts=0;
 while(written<points.length && attempts<limit){
   if(++attempts%2048===0)yield written/(animated?10:4);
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
   shells.fill(0);
   for(let k=0;k<(coherent?active.length:1);k++){
     const c=coherent?active[k]:source;
     const amplitude=c.norm*c.R(r)*c.Y(x,y,z);
     const cos=Math.cos(c.m*phi),sin=Math.sin(c.m*phi);
     const real=amplitude*(c.re*cos-c.im*sin),imag=amplitude*(c.im*cos+c.re*sin);
     re+=real;
     im+=imag;
     shells[2*c.n-2]+=real;
     shells[2*c.n-1]+=imag;
     q+=c.weight*amplitude*amplitude;
   }
   // Cauchy–Schwarz bounds |sum c_j ψ_j|² by active.length * q.
   const threshold=coherent?Math.random()*active.length*q:0;
   const bound=varying?Math.hypot(shells[0],shells[1])+Math.hypot(shells[2],shells[3])+Math.hypot(shells[4],shells[5]):0;
   if(threshold>=(varying?bound*bound:re*re+im*im))continue;
   points[written++]=r*x;
   points[written++]=r*y;
   points[written++]=r*z;
   if(animated){
     // Scale away the absolute density to preserve shader precision in the tails.
     const scale=varying?bound:Math.hypot(re,im);
     points[written++]=varying?threshold/(scale*scale):0;
     for(const value of shells)points[written++]=value/scale;
   }else points[written++]=Math.atan2(im,re);
 }
 return written/(animated?10:4);
}

// Position matrix elements <a|r|b> in Bohr radii. Cache the integrals so
// playback only has to change the relative phases of the coefficients.
const positionElements=new Map();
function positionElement(a,b){
 const key=a.key+':'+b.key;
 if(positionElements.has(key))return positionElements.get(key);
 let radial=0;
 for(let i=0;i<Math.min(a.cdf.length,b.cdf.length);i++){
   const r=(i+.5)*radialStep;
   radial+=r**3*a.R(r)*b.R(r);
 }
 radial*=radialStep*a.norm*b.norm;
 const element=[[0,0],[0,0],[0,0]];
 // For s, p, d the angular integrand is at most degree five.
 // Average over azimuth and use three-point Gauss–Legendre in cos(theta).
 const node=Math.sqrt(3/5);
 for(const [z,w] of [[-node,5/18],[0,4/9],[node,5/18]]){
   for(let j=0;j<8;j++){
     const phi=j*Math.PI/4,s=Math.sqrt(1-z*z);
     const xyz=[s*Math.cos(phi),s*Math.sin(phi),z];
     const angle=(b.m-a.m)*phi;
     const factor=radial*w/8*a.Y(...xyz)*b.Y(...xyz);
     for(let k=0;k<3;k++){
       element[k][0]+=factor*xyz[k]*Math.cos(angle);
       element[k][1]+=factor*xyz[k]*Math.sin(angle);
     }
   }
 }
 positionElements.set(key,element);
 return element;
}

function probabilityCenter(components){
 const pairs=[];
 // Only opposite-parity pairs contribute for shells through n=3.
 for(const a of components.filter(c=>c.key[1]==='p')){
   for(const b of components.filter(c=>c.key[1]!=='p')){
     pairs.push({a,b,element:positionElement(a,b)});
   }
 }
 return rotations=>{
   const center=[0,0,0];
   function coefficient(c){
     const i=2*c.n-2,x=rotations[i],y=rotations[i+1];
     return [c.re*x-c.im*y,c.im*x+c.re*y];
   }
   for(const {a,b,element} of pairs){
     const [ar,ai]=coefficient(a),[br,bi]=coefficient(b);
     // Add both conjugate terms as 2 Re(conj(c_a) c_b <a|r|b>).
     for(let k=0;k<3;k++){
       const [x,y]=element[k];
       center[k]+=2*((ar*br+ai*bi)*x-(ar*bi-ai*br)*y);
     }
   }
   return center;
 };
}
