const fs=require("fs");
const B=10n**12n,r=3028253n,e=10000000n,kap=7n,ceil=(n,d)=>n>=0n?(n+d-1n)/d:n/d;
function isqrt(n){if(n<2n)return n;let s=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let t=(s+n/s)>>1n;if(t>=s)return s;s=t;}}
const idx=(i,j)=>(i+j)*(i+j+1)/2+i;
function rank(t){
 const V=1000000n+t*t,C=1000000n-t*t,S=2000n*t,J=[1n]; const get=(a,b)=>a<0||b<0?0n:J[idx(a,b)];
 let score=0n;
 for(let d=1;d<=30;d++){let num=B*r**BigInt(d),den=(e*V)**BigInt(d);
  for(let j=0;j<=d;j++){
   const k=d-j,q=get(j-1,k)+get(j,k-1),u=V*V*get(j-1,k-1),z=C*q-u;
   J[idx(j,k)]=z;const a=z-u,b=S*q;
   score+=ceil((isqrt(a*a+b*b)+1n)*num,den);
  }
 }
 score+=ceil(2n*B*r**31n*(31n*e-30n*r),e**30n*(e-r)**2n);
 return score;
}
for(const p of process.argv.slice(2)){
 const rows=fs.readFileSync(p,"utf8").trim().split("\n").filter(Boolean).map(JSON.parse);
 const out=rows.map(x=>{const v=rank(BigInt(x.t)),cor=ceil(kap*(v-B),100n);
  return JSON.stringify({...x,base:String(v),rankCorrection:String(cor),total:String(BigInt(x.total)+cor)});
 });
 fs.writeFileSync("base-"+p,out.join("\n")+(out.length?"\n":""));
}
