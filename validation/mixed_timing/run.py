import csv,subprocess,time,math,itertools,sys,os
from pathlib import Path
from statistics import median
names='PRS23 RELPRS PAIRWISE PAIRWISE_L1 KEPPAIR_E10'.split()
fields='tag N active mode eps dt0 min_dt T t ok status stalled wall_tripped hits clamps pc12 steps forces ms cpu_ms x y z E_rel dE'.split()
def read(p):
 return list(csv.DictReader(open(p))) if Path(p).exists() else []
def append(p,r):
 new=not Path(p).exists()
 with open(p,'a') as f:
  w=csv.DictWriter(f,fieldnames=r)
  if new:w.writeheader()
  w.writerow(r)
def once(c,i,v=0,e=0,dump=0,default=0):
 cmd=['build/'+['stock','stock','stock','single','kep'][i]+'/run',c,[2,5,4,4,6][i],v,1e-10 if i==4 else e,dump,default]
 z=subprocess.check_output(list(map(str,cmd)),text=True).strip().split(',')
 assert len(z)==len(fields)
 return dict(c=str(c),variant=str(v),method=names[i],**dict(zip(fields,z)))
def dist(r,b):
 if not all(x['ok']=='1' for x in [r,b]):return math.nan
 return math.dist(*[[float(x[k]) for k in 'xyz'] for x in (r,b)])
def norm(b):return math.hypot(*(float(b[k]) for k in 'xyz'))
def pilot():
 for c in range(4):
  for v in range(2):
   rs=[r for r in read('pilot.csv') if int(r['c'])==c and int(r['variant'])==v]
   for i,e in [(0,0),(1,1e-12),(2,1e-12),(1,1e-13),(2,1e-13)][len(rs):]:
    r=once(c,i,v,e,int(not rs));append('pilot.csv',r);rs.append(r)
    print(c,v,i,e,r['ok'],r['steps'],r['ms'],flush=True)
   b=rs[-1];gap=max(dist(x,y) for x,y in itertools.combinations(rs[1:],2))/norm(b)
   err=dist(rs[0],b)/norm(b)
   print('pilot',c,v,'gap',gap,'PRS',err,'binding',b['E_rel'],flush=True)
   if not (gap<1e-9 and err<=1e-4):break
def timing():
 variants={int(r["c"]):int(r["variant"]) for r in read("lock.csv")}
 assert len(variants)==4
 start=time.monotonic()
 n=0
 cpu=0
 while cpu<1000:
  r=once(4,0);append('warmup.csv',r);n+=1;cpu+=float(r["cpu_ms"])
  assert r['ok']=='1' and r['clamps']==r['hits']=='0'
 p='times.csv';prev=read(p);last=time.monotonic()
 for c in range(19):
  for rep in range(7):
   for slot in range(5):
    j=c*35+rep*5+slot
    if j<len(prev):continue
    i=(slot+rep+c)%5
    r=once(c,i,variants.get(c,0),dump=int(rep==slot==0))
    append(p,dict(seq=j,rep=rep,slot=slot,unix=time.time(),load1=os.getloadavg()[0],**r))
    now=time.monotonic()
    if slot==4 or now-last>15:
     print(j+1,'/665',r['tag'],rep,'elapsed',round(now-start),'ETA',round((now-start)*(664-j)/(j+1-len(prev))),flush=True);last=now
if __name__=='__main__':
 if sys.argv[1]=='pilot':pilot()
 else:timing()
