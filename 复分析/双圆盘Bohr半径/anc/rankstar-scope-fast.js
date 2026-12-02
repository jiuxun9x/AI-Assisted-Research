const fs=require("fs");
const [which,nRaw,...ts]=process.argv.slice(2),P=Number(nRaw); if(P%4||P<32) throw Error('phase count');
const row=JSON.parse(fs.readFileSync('rankstar-scope.json','utf8'))[Number(which)];
const conf=row.slice(2,9);
const [u,b,du,db,d,e,h]=conf;
const R=3028253n,G=16;
let template=fs.readFileSync('3024-first-jet-adaptive-grid.js','utf8').split('const cnt=')[0];
template=template.replace('rr=30240n,rd=100000n','rr='+R+'n,rd=10000000n').replace('.6048-', '.6056506-').replace('qs=1/16','qs=1/10').replace('*.018125','*.0285')
.replace('vs.push({x,y,z,h,j});','vs.push({x,y,z,h,j,bb:b/1000,uu:u/1000});').replace('if(sc>top)top=sc;','sc-=.04868*sp*sp*v.bb*v.bb+.00641*sp*cp*cp*(v.bb*v.bb+v.uu*v.uu); if(sc>top)top=sc;')
.replace('u=-270;u<=270;u+=54','u=-'+u+';u<='+u+';u+='+du).replace('b=-130;b<=130;b+=65','b=-'+b+';b<='+b+';b+='+db);
const l=template.indexOf('const sg='),r=template.indexOf('const zeros=');
template=template.slice(0,l)+`
const sg=QPH/4, mod=k=>(k+QPH)%QPH, Q0=10n**40n, pi=31415926535897932384626433832795028841971n;
const unit=[];
for(let i=0;i<sg;i++){
 const p=pi*BigInt(i)/(2n*BigInt(sg)),xx=p*p/Q0;
 let a=Q0,b=p,c=a,s=b;
 for(let k=1n;k<=24n;k++){a=(a*xx/Q0)/((2n*k)*(2n*k-1n));b=(b*xx/Q0)/((2n*k)*(2n*k+1n));c+=k%2n?-a:a;s+=k%2n?-b:b;}
 unit.push([c,s]);
}
const phase0=Array.from({length:QPH},(_,i)=>{let [a,b]=unit[i%sg];for(let k=0;k<Math.floor(i/sg);k++)[a,b]=[-b,a];return [Number(floor(a*B,Q0))/W,Number(floor(b*B,Q0))/W];});
const phase=i=>phase0[mod(i)];
`+template.slice(r);
template+=`
const out=[n,QPH,vs.length,qs0.length,div,mix,...w,...L,...R];
for(const a of Er)out.push(...a);for(const a of Ez)out.push(...a);
out.push(...phase0.map(x=>x[0]),...phase0.map(x=>x[1]));
for(const a of qs0)out.push(...a);
for(const v of vs)out.push(v.x,v.y,v.z,.04868*sp*sp*v.bb*v.bb+.00641*sp*cp*cp*(v.bb*v.bb+v.uu*v.uu),...v.h,...v.j);
text(out);
`;
let post=fs.readFileSync('3024-first-jet-central-post.js','utf8').replace('rd=100000n','rd=10000000n').replace('16*2*G*G','10*2*G*G').replaceAll('d*d*u,8n','d*d*u,5n').replace('29n*B,1600n','57n*B,2000n').replace('dist,270n,130n','dist,'+u+'n,'+b+'n').replace('54n**2n+65n**2n',du+'n**2n+'+db+'n**2n').replace('(a*a+b*b)','(7*a*a+10*a*b+7*b*b)');
const f=new Function("tn","td","QPH","text",template);
const calc=new Function("tn","td","N","G","rr","dist","extent","hessian","step","capraw",post);
for (const a of ts){
 const t=BigInt(a),x=calc(t,1000n,10,G,R,BigInt(d),BigInt(e),BigInt(h),0n,0);
 let a0;f(t,1000n,P,y=>a0=y);
 const buf=Buffer.allocUnsafe(8*a0.length);for(let i=0;i<a0.length;i++)buf.writeDoubleLE(a0[i],8*i);
 const pth='/tmp/bohr-kernel-'+process.pid+'-'+a+'.bin';
 fs.writeFileSync(pth,buf);let o;try{o=JSON.parse(require('child_process').execFileSync('./haar-kernel',[pth]));}finally{fs.unlinkSync(pth);}
 
 const denom=BigInt(6*P*P*49),adu=BigInt(x.angular)*BigInt(G*G*484),ang=(adu+denom-1n)/denom;
 const v=1000000n+t*t,c=1000000n-t*t,ss=2000n*t,W=10n**12n;
 const ceil=(a,b)=>(a+b-1n)/b;
 const vert=ceil(W*4868n*BigInt(db*db)*ss*ss,400000000000n*v*v)
     +ceil(W*641n*BigInt(du*du+db*db)*ss*c*c,400000000000n*v*v*v);
 console.log(JSON.stringify({t:Number(t),P,...o,angular:String(ang),vert:String(vert),total:String(BigInt(o.cap)+ang+BigInt(x.lift)+BigInt(x.tail)+BigInt(x.calc)+vert)}));
}
