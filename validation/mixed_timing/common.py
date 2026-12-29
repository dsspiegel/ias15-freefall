from lock import *
for v in [14,15,16]:
 for c in [0,1]:
  z=[r for r in read('locator.csv') if int(r['c'])==c and int(r['variant'])==v]
  for i in [0,2][len(z):]:
   r=once(c,i,v,dump=int(i==0));append('locator.csv',r);z.append(r)
  err=dist(*z)/norm(z[1])
  print('locator',v,c,err,flush=True)
  if err<=1e-4:break
  rs=refs(c,v)
  if not rs:append('pilot.csv',z[0]);rs.append(z[0])
  for i,e in [(1,1e-12),(2,1e-12),(1,1e-13),(2,1e-13)][len(rs)-1:]:
   r=once(c,i,v,e);append('pilot.csv',r);rs.append(r)
  gap=max(dist(x,y) for x,y in itertools.combinations(rs[1:],2))/norm(rs[-1])
  print('gap',v,c,gap,flush=True)
  if gap>=1e-8 or dist(rs[0],rs[-1])/norm(rs[-1])<=1e-4:break
 else:
  Path('shared').write_text(str(v))
  break
