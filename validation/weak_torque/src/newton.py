"""Deterministic, guarded Newtonian experiments. All physical initial conditions stored."""
import csv,math,subprocess,sys,time
from pathlib import Path
from math import pi,sin,cos,sqrt
import numpy as np
from scipy.spatial.transform import Rotation
ETA=(5040e-9)**(1/7)
delta=.04
B=sqrt(2)*sin(delta/2)
policies={'ref1':(0,.088,1.),'ref2':(0,.055,1.),'stock':(7,ETA,1.),
          'raw':(0,ETA,1.),'mild':(15,ETA,1.),'pivot':(15,ETA,1e6**(1/7-1/15)),
          's9':(15,.26,1.),'strict7':(7,.075,1.)}
labels='ok rc stall t sec calls accepted rejected clamps hits pc12 pairs checks oracle steps tz0 tz1 tz2 h16 maxh'.split()
extra='passages hsum hpeak sin cos'.split()
def ic(kind,S,seed):
    rot=Rotation.from_rotvec(np.array([.41,.23,.57])*seed).as_matrix()
    def body(m,x,v):return [m,*(rot@x),*(rot@v)]
    if kind=='binary':
        e=S;d=1+e;v=sqrt((1-e)/d)
        return [body(.5,[j*d/2,0,0],[0,j*v/2,0]) for j in [-1,1]],(1-e)**1.5,rot
    if kind.startswith('detune'):
        d=.025 if kind=='detune1' else .08
        a=1+(-1)**seed*d/(12*pi*32)
        b0=sqrt(2)*sin(d/2)
        u=-pi/2-d/2;w=-pi/2+d/2
        m=b0**3/(2*S)
        return [[1.]+[0.]*6,body(m,[cos(u),sin(u),0],[-sin(u),cos(u),0]),
                body(m,[a*cos(w),0,a*sin(w)],[-sin(w)/sqrt(a),0,cos(w)/sqrt(a)])],b0/sqrt(2),rot
    u=-pi/2-delta/2;w=-pi/2+delta/2
    m=B**3/(2*S)
    return [[1.]+[0.]*6,body(m,[cos(u),sin(u),0],[-sin(u),cos(u),0]),
            body(m,[cos(w),0,sin(w)],[-sin(w),0,cos(w)])],B/sqrt(2),rot
def tasks(stage):
    if stage=='detune':
        test={k:policies[k] for k in ['ref1','ref2','stock','s9','strict7']}
        test.update(cap=(-7,ETA,1.),rawcap=(0,.5469158009882763,1.))
        for kind in ('detune1','detune2'):
            for S in [1e5,1e6,1e7,1e8]:
                for seed in range(31,37):
                    for name,params in test.items():yield kind,S,seed,32,name,*params
    if stage=='binary':
        for e in [0.,.6]:
            for eta in [ETA,.5,.7,.85,1.,1.15,1.3]:
                for N in [128,1024]:
                    for seed in range(6):
                        yield stage,e,seed,N,'stock' if eta==ETA else str(eta),7,eta,1.
    if stage=='exchange':
        for S in [1e5,1e6,1e7,1e8]:
            for seed in range(8):
                for N in [1,8,64]:
                    for name,params in policies.items():yield stage,S,seed,N,name,*params
def stream(stage,tasks):
    out=Path('data/'+stage+'.csv')
    done=set()
    if out.exists():
        with out.open() as f:done={int(r['index']) for r in csv.DictReader(f)}
    proc=subprocess.Popen(['build/capped/run' if stage=='detune' else 'build/run'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
    start=time.monotonic()
    with out.open('a') as f:
        header=False
        for j,(kind,S,seed,N,name,p,eta,b) in enumerate(tasks):
            if j in done:continue
            initial,unit,rot=ic(kind,S,seed)
            eps=1e-9 if eta==ETA else eta**7/5040
            dt=unit*.03*(1+seed*.17)
            floor=1e-13*unit;T=2*pi*N
            state=' '.join(map(str,np.array(initial).ravel().tolist()))
            print(len(initial),p,b,eps,dt,floor,T,1,state,file=proc.stdin,flush=True)
            a=proc.stdout.readline().split()
            assert len(a)==len(labels)+len(extra)+6*len(initial),(j,a)
            r=dict(index=j,kind=kind,param=S,seed=seed,periods=N,name=name,p=p,eta=eta,b=b,eps=eps,dt=dt,floor=floor,T=T,initial=state)
            r.update(zip(labels,a))
            r['final']=' '.join(a[len(labels):-len(extra)])
            r.update(zip(extra,a[-len(extra):]))
            if not header:
                w=csv.DictWriter(f,fieldnames=list(r));header=True
                if not done:w.writeheader()
            w.writerow(r);f.flush()
            if j%40==0:print(stage,j,round(time.monotonic()-start,2),flush=True)
    proc.stdin.close()
    assert proc.wait()==0
if __name__=='__main__':
    for stage in sys.argv[1:]:stream(stage,tasks(stage))
