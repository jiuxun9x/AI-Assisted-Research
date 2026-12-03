const tab=require('./rankstar-scope.json');
const assert=(t,s)=>{if(!t)throw Error(s);};
const B=10n**12n;
const isqrt=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}};
const ceil=(a,b)=>(a+b-1n)/b;
const r=3028253n,d=10n**7n;
for(let i=0;i<tab.length;i++){
 const [a,b,u,v,du,dv,dx,e,h,p]=tab[i];
 assert(i===0?a===150:a===tab[i-1][1],'polar left bounds');
 assert(i<tab.length-1||b===700,'polar last bound');
 assert(2*u%du===0&&2*v%dv===0&&p%4===0,'grid bounds');
 const ss=BigInt(u*u+v*v),M=10n**6n;
 assert(ss<BigInt(e*e)&&BigInt((1000-dx)**2)<M-ss,'active extent');
 assert(BigInt(h*h)*(M-ss)**3n>M**4n,'active Hessian');
 assert(ss*100n<40n*M&&BigInt(v*v)*100n<12n*M,'curvature box');
}
// Curvature of the polar interpolation: base, defect, penalties, balanced baseline.
let K0=0n,KL=0n;
for(let n=2n;n<=36n;n++){
 const weight=ceil((isqrt((n+1n)*B*B)+1n)*r**n,d**n)*(n===36n?2n:1n);
 K0+=8n*n*n*weight;
 const cubes=(n*(n-1n)/2n)**2n;
 KL+=ceil(8n*(n**3n+2n*cubes)*weight,10n);
}
const K=ceil(107n*K0,100n)+KL+228n*B/1000n
   +4868n*12n*12n*B/(100000n*100n)+641n*48n*40n*B/(100000n*100n);
assert(K<26n*B,'polar curvature');
// Trig input: Machin bounds and the alternating Taylor series at pi/2.
const p10=10n**46n;
function atan(k,n){let a=0n;for(let j=0n;j<=n;j++){const l=p10/((2n*j+1n)*k**(2n*j+1n));a+=(j%2n===0n?l:-l);}return a;}
const pi=31415926535897932384626433832795028841971n;
const ml=16n*atan(5n,33n)-4n*atan(239n,32n)-1000n;
const mu=16n*atan(5n,32n)-4n*atan(239n,33n)+1000n;
assert(ml>pi*10n**6n&&mu<(pi+1n)*10n**6n,'pi bracket');
console.log(JSON.stringify({polarCurvatureUpperScaled:String(K),curvatureScale:String(B)}));
