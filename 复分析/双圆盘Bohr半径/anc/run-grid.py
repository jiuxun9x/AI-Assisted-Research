import concurrent.futures as f,math,json,subprocess
R=json.load(open("rankstar-scope.json"))
def make(z):
 i,p,t=z
 raw=subprocess.check_output(["node","rankstar-scope-fast.js",str(i),str(p),str(t)]).decode()
 return i,t,raw
J=[]
for i,(a,b,_,_,_,_,_,_,_,p) in enumerate(R):
 k=math.ceil((b-a)/(15 if 3<=i<=5 else 23))
 for j in range(k+1):
  t=a+round((b-a)*j/k)
  J.append((i,p,t))
out=[[] for i in R]
with f.ThreadPoolExecutor(max_workers=7) as ex:
 for i,t,s in ex.map(make,J):
  out[i].append(s)
  print(i,t,s.strip(),flush=True)
for i,a in enumerate(out):
 open(f'rankstar-scope-{i}.log','w').writelines(a)
