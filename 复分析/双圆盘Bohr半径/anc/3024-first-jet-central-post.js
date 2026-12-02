const B=10n**12n,W=Number(B),rd=100000n,qs=1/16;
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
let xcap=0n;
for(let d=1;d<=N;d++)for(let j=0;j<=d;j++){
 const k=d-j,index=id(j,k),ds=V**BigInt(d),
 G=[[I[index]-C*get(I,j,k-1),0n],[0n,S*get(I,j-1,k)],[0n,S*get(I,j,k-1)],[I[index]-C*get(I,j-1,k),0n]];
 for(let b=0;b<4;b++){const u=tr(G,P[b]).map(v=>floor(v*B,ds));if(abs(u[0])+abs(u[1])>3n*B)throw Error("H coefficients");Hr[b][index]=Number(u[0])/W;Hi[b][index]=Number(u[1])/W;if(b===1&&d>=2)xcap+=ceil((isqrt((abs(u[0])+1n)**2n+(abs(u[1])+1n)**2n)+1n)*ceil(B*rr**BigInt(d),rd**BigInt(d)),B);}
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
 let s=0n;for(let q=0;q<4;q++){
 const z0=Ei[4*q][id(j-a,k-b)],z1=Ei[4*q+1][id(j-a,k-b)],z2=Ei[4*q+2][id(j-a,k-b)],z3=Ei[4*q+3][id(j-a,k-b)];
 const z=w===0?A(z0,z1):w===1?z1:w===2?A(sm(z2,-S),sm(z3,C)).map(x=>floor(x,V)):A(sm(z2,C),sm(z3,S)).map(x=>floor(x,V));
 s+=(abs(z[0])+3n)**2n+(abs(z[1])+3n)**2n;
 }
 m+=[1000n,dist,270n,130n][w]*(isqrt(2n*s)+1n);
 }
  angularDer+=ceil(m,1000n)*BigInt((a+b===0?1:2)*(a*a+b*b))*rr1;
 }
}
const angular=ceil(angularDer,BigInt(16*2*G*G)*B); // in 1e12 scale, multiplying sigma=1/16
let lx=0n,tail0=0n,tail1=0n,polar=0n;
for(let dd=1;dd<=31;dd++){const d=BigInt(dd), u=ceil((isqrt((d+1n)*B*B)+1n)*ceil(B*rr**d,rd**d),B)*(dd===31?2n:1n);
 if(dd>=2)lx+=ceil(d*d*u,8n); if(dd>N){tail0+=2n*u;tail1+=ceil(d*d*u,8n);}polar+=ceil((32n*d*d+d*d*(d+1n)**2n)*u,4n);
}
const lift=ceil((xcap+tail0+lx+ceil(29n*B,1600n))*hessian*(54n**2n+65n**2n),8000000000n);
const tail=tail0+tail1;
const cap=BigInt(capraw),calc=10000000n,total=cap+angular+lift+tail+calc;
return Object.fromEntries(Object.entries({cap,angular,lift,tail,calc,total,xcap,lx,polar,ok:total<B}).map(([k,v])=>[k,typeof v==="bigint"?String(v):v]));