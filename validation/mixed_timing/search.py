from run import *
for c in range(4):
 def evaluate(rs):
  b=rs[-1];gap=max(dist(x,y) for x,y in itertools.combinations(rs[1:],2))/norm(b)
  err=dist(rs[0],b)/norm(b)
  print('check',c,b['variant'],gap,err,b['E_rel'],flush=True)
  return err>1e-4
 def group(v):return [r for r in read('pilot.csv') if int(r['c'])==c and int(r['variant'])==v]
 if evaluate(group(0)):continue
 if group(1) and evaluate(group(1)):continue
 for v in range(2,10):
  rs=[r for r in read('locator.csv') if int(r['c'])==c and int(r['variant'])==v]
  for i in [0,2][len(rs):]:
   r=once(c,i,v,dump=int(i==0));append('locator.csv',r);rs.append(r)
  gap=dist(*rs)/norm(rs[1])
  print('locate',c,v,gap,flush=True)
  if gap>1e-4:
   z=group(v)
   if not z:append('pilot.csv',rs[0]);z.append(rs[0])
   for i,e in [(1,1e-12),(2,1e-12),(1,1e-13),(2,1e-13)][len(z)-1:]:
    r=once(c,i,v,e);append('pilot.csv',r);z.append(r)
   if evaluate(z):break
   if dist(z[0],z[-1])/norm(z[-1])>1e-4:break
