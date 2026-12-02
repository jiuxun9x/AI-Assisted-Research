const fs=require("fs"), read=n=>fs.existsSync(n)?fs.readFileSync(n,"utf8").trim().split("\n").filter(Boolean).map(x=>JSON.parse(x)):[];
const M=10n**12n, print=x=>JSON.stringify(x,(_,v)=>typeof v==="bigint"?v.toString():v);
function bridge(a,lo,hi,K,T){const d=new Map();for(const x of a){const n=BigInt(x.total);if(x.t>=lo&&x.t<=hi&&(!d.has(x.t)||n<d.get(x.t)))d.set(x.t,n);}
const s=[...d].sort((x,y)=>x[0]-y[0]),out=[];let top=0n;for(let i=1;i<s.length;i++){const [a,x]=s[i-1],[b,y]=s[i],j=BigInt(b-a),L=BigInt(K)*j*j*M/2000000n,D=y-x;let z=x>y?x:y;
if(D<L&&D>-L){const p=(L+D)**2n,w=4n*L;z=x+(p+w-1n)/w;}if(z>top)top=z;out.push({a,b,z,ok:z<=T});}
return {ready:s[0]?.[0]===lo&&s.at(-1)?.[0]===hi,top,out};}
const conf=JSON.parse(fs.readFileSync('rankstar-scope.json','utf8'));
const all=conf.map(([a,b],i)=>bridge(read('base-rankstar-scope-'+i+'.log').concat(read('base-rankstar-scope-fill-'+i+'.log'),read('base-rankstar-scope-extra-'+i+'.log'),read('base-rankstar-scope-refine-'+i+'.log')),a,b,26,M));
console.log(print(all));
