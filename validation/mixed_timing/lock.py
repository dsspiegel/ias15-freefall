from run import *
def refs(c,v):return [r for r in read('pilot.csv') if int(r['c'])==c and int(r['variant'])==v]
def select():
 out=[]
 for c in range(4):
  z=[]
  for v in [0,1,3,10,11,12,13,14,15,16]:
   rs=refs(c,v)
   if not rs:continue
   assert len(rs)==5 and all(r['ok']=='1' and r['hits']==r['clamps']=='0' for r in rs)
   b=rs[-1];gap=max(dist(x,y) for x,y in itertools.combinations(rs[1:],2))/norm(b)
   err=dist(rs[0],b)/norm(b)
   tgap=dist(*rs[-2:])/norm(b)
   d=dict(c=c,tag=b['tag'],variant=v,tight_gap=tgap,max_gap=gap,strict=int(gap<1e-9),PRS_err=err)
   out.append(d)
   if err>1e-4:z.append(d)
  chosen=next((d for d in z if d['tight_gap']<1e-9),min(z,key=lambda d:d['max_gap']))
  if c<2 and Path("shared").exists():chosen=next(d for d in z if d["variant"]==int(Path("shared").read_text()))
  print(chosen,flush=True)
  append('lock.csv',chosen)
 for d in out:append('reference_summary.csv',d)
if __name__=='__main__':
 assert not Path('lock.csv').exists()
 select()
