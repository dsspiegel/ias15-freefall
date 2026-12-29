from run import *
raw=read('times.csv')
for c in range(19):
 group=raw[35*c:35*c+35]
 assert len(group)==35
 for j in range(7):
  rows=group[5*j:5*j+5]
  assert len(set(r['method'] for r in rows))==5
  a,b=[next(r for r in rows if r['method']==m) for m in names[2:4]]
  for k in 'x y z E_rel dE forces steps t pc12'.split():assert a[k]==b[k],(c,j,k)
  for r in rows:
   assert int(r['mode'])==[2,5,4,4,6][names.index(r['method'])]
   assert float(r['eps'])==(1e-10 if r['mode']=='6' else 1e-11 if 9<=c<=11 else 1e-9)
 for m in names:
  z=[r for r in group if r['method']==m]
  assert len(set(tuple(r[k] for k in 'x y z E_rel dE forces steps t pc12'.split()) for r in z))==1
 if c<4:
  k=[50,200,200,5][c];r=group[0]
  ic=read('ic/'+r['tag']+'_'+r['variant']+'.csv')
  a,b=ic[k:k+2];h=float.fromhex
  m=h(a['m'])+h(b['m']);d=h(b['x'])-h(a['x']);v=h(b['vy'])-h(a['vy'])
  assert abs(d*v*v/m-.5)<1e-10
  assert math.isclose(2*math.pi*math.sqrt((d/1.5)**3/m),float(r['min_dt'])*1e13,rel_tol=1e-10)
  assert math.isclose((h(a['x'])+h(b['x']))/2,[5,5,1.5,1.6][c])
  print(c,m,d,v)
assert sum(float(r['cpu_ms']) for r in read('warmup.csv'))>=1000
print('Checked 665 repetitions, 133 paired screen comparisons, 4 binary initial states and CPU warmup.')
