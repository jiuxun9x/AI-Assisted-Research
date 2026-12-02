const N=10,G=16,m=4,B=10n**12n,W=Number(B),rr=30240n,rd=100000n,qs=1/16;
const V=td*td+tn*tn,C=td*td-tn*tn,S=2n*tn*td;
const n=(N+1)*(N+2)/2,id=(j,k)=>(j+k)*(j+k+1)/2+j;
const a0=[0n,0n],one=[1n,0n],m1=[-1n,0n],ii=[0n,1n],ni=[0n,-1n],cc=[C,0n],ss=[0n,S];
const abs=x=>x<0n?-x:x,A=(a,b)=>[a[0]+b[0],a[1]+b[1]],M=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],sm=(a,s)=>[a[0]*s,a[1]*s],nt=(a)=>sm(a,-1n);
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
function isqrt(a){if(a===0n)return 0n;let x=1n<<BigInt(Math.ceil(a.toString(2).length/2));for(;;){const y=(x+a/x)>>1n;if(y>=x)return x;x=y;}}
const I=Array(n).fill(0n),J=Array(n).fill(0n);I[0]=J[0]=1n;
const get=(F,j,k)=>j<0||k<0?0n:F[id(j,k)];
const L=new Int32Array(n),R=new Int32Array(n);L[0]=R[0]=-1;
const w=new Float64Array(n);
for(let d=1;d<=N;d++)for(let j=0;j<=d;j++){const k=d-j,t=id(j,k);
 I[t]=C*(get(I,j-1,k)+get(I,j,k-1))-V*V*get(I,j-1,k-1);J[t]=I[t]+C*(get(J,j-1,k)+get(J,j,k-1))-V*V*get(J,j-1,k-1);
 L[t]=j===0?-1:id(j-1,k);R[t]=k===0?-1:id(j,k-1);w[t]=Number(ceil(B*rr**BigInt(d),rd**BigInt(d)))/W;
}
const P=[[one,a0,a0,one],[a0,one,one,a0],[a0,ni,ii,a0],[one,a0,a0,m1]];
function mm(a,b){return [A(M(a[0],b[0]),M(a[1],b[2])),A(M(a[0],b[1]),M(a[1],b[3])),A(M(a[2],b[0]),M(a[3],b[2])),A(M(a[2],b[1]),M(a[3],b[3]))];}
function tr(a,b){return A(A(M(a[0],b[0]),M(a[1],b[2])),A(M(a[2],b[1]),M(a[3],b[3])));}
const Zs=[[1,0,[[V,0n],a0,a0,a0]],[0,1,[a0,a0,a0,[V,0n]]],[1,1,[[-V*C,0n],[0n,V*S],[0n,V*S],[-V*C,0n]]]],
Ts=[[0,0,[cc,ss,ss,cc]],[1,0,[a0,a0,a0,[-V*V,0n]]],[0,1,[[-V*V,0n],a0,a0,a0]]];
const Ei=Array.from({length:16},()=>Array(n).fill(a0)),Hr=Array.from({length:4},()=>new Float64Array(n)),Hi=Array.from({length:4},()=>new Float64Array(n));
const coeffs=[];
for(let d=1;d<=N;d++)for(let j=0;j<=d;j++){
 const k=d-j,index=id(j,k),ds=V**BigInt(d),
 G=[[I[index]-C*get(I,j,k-1),0n],[0n,S*get(I,j-1,k)],[0n,S*get(I,j,k-1)],[I[index]-C*get(I,j-1,k),0n]];
 for(let b=0;b<4;b++){const u=tr(G,P[b]).map(v=>floor(v*B,ds));if(abs(u[0])+abs(u[1])>3n*B)throw Error("H coefficients");Hr[b][index]=Number(u[0])/W;Hi[b][index]=Number(u[1])/W;}
 for(let a=0;a<4;a++)for(let b=0;b<4;b++){
  let u=a0;for(const [aa,bb,X] of Zs)for(const [cc,dd,Y] of Ts){const z=get(J,j-aa-cc,k-bb-dd);if(z)u=A(u,sm(tr(mm(mm(X,P[a]),Y),P[b]),-z));}
  const q=u.map(v=>floor(v*B,2n*ds*V));if(abs(q[0])+abs(q[1])>10n*B)throw Error("E coefficient");Ei[4*a+b][index]=q;
 }
}
let angularDer=0n;
for(let d=1;d<=N;d++)for(let j=0;j<=d;j++){
 let k=d-j;const rr1=ceil(B*rr**BigInt(d),rd**BigInt(d));
 for(let a=0;a<=j;a++)for(let b=0;b<=k;b++)if(a+b<d){
  let m=0n;for(let w=0;w<4;w++){
   let s=0n;for(let q=0;q<4;q++){const u=Ei[4*q+w][id(j-a,k-b)];s+=(abs(u[0])+1n)**2n+(abs(u[1])+1n)**2n;}
   m+=(w<2?100n:13n)*(isqrt(2n*s)+1n);
  }
  angularDer+=ceil(m,100n)*BigInt((a+b===0?1:2)*(a*a+b*b))*rr1;
 }
}
const angular=ceil(angularDer,BigInt(16*2*G*G)*B); // in 1e12 scale, multiplying sigma=1/16
const Er=Ei.map(a=>Float64Array.from(a,v=>Number(v[0])/W)), Ez=Ei.map(a=>Float64Array.from(a,v=>Number(v[1])/W)),p=[];
for(let q=0;q<4;q++)for(let j=0;j<G;j++){
 let x=BigInt(G*G-j*j),y=BigInt(2*G*j),de=BigInt(G*G+j*j);for(let z=0;z<q;z++)[x,y]=[-y,x];
 p.push([Number(floor(B*x,de))/W,Number(floor(B*y,de))/W]);
}
const qs0=[],seen=new Set();for(let k=0;k<3;k++)for(let a of [-m,m])for(let b=-m;b<=m;b+=2)for(let c=-m;c<=m;c+=2){
 const v=[0,0,0];v[k]=a;v[(k+1)%3]=b;v[(k+2)%3]=c;const key=v.join(",");if(seen.has(key))continue;seen.add(key);
 const x=isqrt(BigInt(a*a+b*b+c*c)*B*B);qs0.push(v.map(z=>Number(floor(BigInt(21*z)*B*B,20n*(x+(z<0?0n:1n))))/W));
}
const vs=[], cp=Number(C)/Number(V), sp=Number(S)/Number(V),div=cp*cp-sp*sp,mix=2*cp*sp;
for(let u=-270;u<=270;u+=54)for(let b=-130;b<=130;b+=65){
 const x=Number(isqrt(BigInt(1000000-u*u-b*b)*B*B/1000000n))/W;
 const y=(-sp*u+cp*b)/1000,z=(cp*u+sp*b)/1000;
 const a=[1,x,y,z],h=new Float64Array(n),j=new Float64Array(n);for(let i=1;i<n;i++)for(let d=0;d<4;d++){h[i]+=a[d]*Hr[d][i];j[i]+=a[d]*Hi[d][i];}
 vs.push({x,y,z,h,j});
}

const sg=G*(2**Dmax),p0=new Map();const mod=i=>(i+4*sg)%(4*sg);
const phase=i=>{i=mod(i);if(p0.has(i))return p0.get(i);const q=Math.floor(i/sg),j=BigInt(i%sg),H=BigInt(sg),de=H*H+j*j;let x=H*H-j*j,y=2n*H*j;for(let a=0;a<q;a++)[x,y]=[-y,x];let v=[Number(floor(B*x,de))/W,Number(floor(B*y,de))/W];p0.set(i,v);return v;};
const zeros=()=>new Float64Array(n), mpA=new Map(), mpT=new Map();
function first(x){const hit=mpA.get(x);if(hit)return hit;const [xr,xi]=phase(x),ar=Er.map(zeros),ai=Er.map(zeros);
 for(let a=0;a<16;a++)for(let j=1;j<n;j++){const k=L[j],u=k<0?0:ar[a][k],v=k<0?0:ai[a][k];ar[a][j]=Er[a][j]+xr*u-xi*v;ai[a][j]=Ez[a][j]+xi*u+xr*v;}const out=[ar,ai];mpA.set(x,out);return out;}
function node(x,y){x=mod(x);y=mod(y);if(x>y)[x,y]=[y,x];const key=x*(4*sg)+y;const hit=mpT.get(key);if(hit!==undefined)return hit;const [ar,ai]=first(x);
 const [yr,yi]=phase(y),br=Er.map(zeros),bi=Er.map(zeros),Pr=Er.map(zeros),Pi=Er.map(zeros);
 for(let a=0;a<16;a++)for(let j=1;j<n;j++){const k=R[j],u=k<0?0:br[a][k],v=k<0?0:bi[a][k];br[a][j]=ar[a][j]+yr*u-yi*v;bi[a][j]=ai[a][j]+yi*u+yr*v;Pr[a][j]=2*br[a][j]-Er[a][j];Pi[a][j]=2*bi[a][j]-Ez[a][j];}
 let top=0;let ar0=Hr.map(zeros),ai0=Hi.map(zeros);
 for(const [a,b,c] of qs0){
  for(let q=0;q<4;q++)for(let j=1;j<n;j++){ar0[q][j]=qs*(Pr[q][j]+a*Pr[4+q][j]+b*Pr[8+q][j]+c*Pr[12+q][j]);ai0[q][j]=qs*(Pi[q][j]+a*Pi[4+q][j]+b*Pi[8+q][j]+c*Pi[12+q][j]);}
  for(const v of vs){let sc=0;for(let j=3;j<n;j++){
    const q=v.h[j]+ar0[0][j]+v.x*ar0[1][j]+v.y*ar0[2][j]+v.z*ar0[3][j],r=v.j[j]+ai0[0][j]+v.x*ai0[1][j]+v.y*ai0[2][j]+v.z*ai0[3][j];
    const w0=q*q+r*r,m=Math.sqrt(w0)+1e-8;if(m*m<w0*(1+2**(-48)))throw Error("sqrt");sc+=w[j]*m;
   }
   sc+=.6048-(1+a*v.x+b*(div*v.y+mix*v.z)+c*(div*v.z-mix*v.y))*.018125;
   if(sc>top)top=sc;
  }
 }
 const out=BigInt(Math.ceil(top*W)+1);mpT.set(key,out);return out;
}
const cnt=Array(Dmax+1).fill(0);
function cell(x,y,h,d){let p=0n;for(const [i,j] of [[x,y],[x+h,y],[x,y+h],[x+h,y+h]]){const v=node(i,j);if(v>p)p=v;}
 let q=ceil(A0,4n**BigInt(d));if(p+q<=T0||d===Dmax){cnt[d]++;return p+q;}
 let best=0n;const z=h/2;for(const [i,j] of [[x,y],[x+z,y],[x,y+z],[x+z,y+z]]){const v=cell(i,j,z,d+1);if(v>best)best=v;}return best;
}
const h=2**Dmax;let top=0n;
for(let i=0;i<4*G;i++)for(let j=i;j<4*G;j++){const x=cell(i*h,j*h,h,0);if(x>top)top=x;}
text({cap:String(top),nodes:mpT.size,leaves:cnt});
