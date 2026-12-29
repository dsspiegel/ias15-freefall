"""Session 14 RELPRS fill, Codex. Reuse Session 12 ordering, physics and replay."""
import bisect, cmath, csv, hashlib, math, subprocess, sys
from pathlib import Path
from observables import measure, exact, torque, H, W

V=Path('../../ias15-freefall/validation')
ARCHIVE=V/'weak_torque/data/exchange.csv'
SCALES=(1e7,1e8,1e6,1e5)
MODES=('PAIRWISE','PRS23','GLOBAL','RELPRS')
FIELDS='completed status stalled wall_capped t calls steps rejected floor_clamps floor_hits iterations_max_exceeded pairwins passages hsum sin cos'.split()
ARCHIVE_KEYS='S mode seed frac absfrac replay miss calls steps rejected pairwins length lock drift nominal_lock'.split()
EXTRA='m1_over_Mstar m2_over_Mstar transfer ref2_transfer ref1_transfer reference_gap delta_transfer abs_delta_transfer resolved'.split()
HEADER=ARCHIVE_KEYS+EXTRA+[k for k in FIELDS if k not in ARCHIVE_KEYS]+['T','dt0','min_dt','epsilon','input_index','reference_index','final','trace_sha256','stock_final_match']

def read(p):
    with open(p,newline='') as f:
        return list(csv.DictReader(x for x in f if not x.startswith('#')))

def check_ref(r,stock):
    assert r['rc']=='0' and r['p']=='0' and r['b']=='1.0'
    assert all(r[k]==stock[k] for k in ('initial','T','dt','floor','seed','param'))
    assert float(r['floor'])>0 and float(r['eta'])=={'ref1':.088,'ref2':.055}[r['name']]
    return measure(r)[0] # also checks completion, epochs, floor and iteration counts

def integrate(stock,mode,S,y1,y2,total):
    values=list(map(float,stock['initial'].split()))
    star,m,m2=values[::7]
    assert star==1 and m==m2 and math.isclose(m,(math.sqrt(2)*math.sin(.02))**3/(2*S),rel_tol=1e-14)
    assert float(stock['eps'])==1e-9 and float(stock['floor'])>0 and float(stock['T'])==128*math.pi
    payload=' '.join(stock[k] for k in ('eps','dt','floor','T','initial'))+'\n'
    raw=subprocess.check_output(['build/weak_torque',mode],input=payload.encode(),timeout=25)
    lines=raw.decode().splitlines()
    z=lines.pop().split()
    assert len(z)==len(FIELDS)+18
    row=dict(zip(FIELDS,z))
    row.update(S=S,mode=mode,seed=stock['seed'],m1_over_Mstar=m/star,m2_over_Mstar=m2/star,
               T=stock['T'],dt0=stock['dt'],min_dt=stock['floor'],epsilon=stock['eps'],
               input_index=stock['index'],reference_index=y2[0],ref1_transfer=y1,ref2_transfer=y2[1],
               reference_gap=abs(y1-y2[1]),trace_sha256=hashlib.sha256(raw).hexdigest(),
               final=' '.join(z[len(FIELDS):]))
    if row['completed']!='1':
        return row
    assert row['status']==row['stalled']=='0' and float(row['t'])==float(stock['T'])
    assert row['floor_hits']==row['floor_clamps']==row['iterations_max_exceeded']=='0'
    steps=[tuple(map(float,line.split()[1:])) for line in lines]
    assert len(steps)==int(row['steps']) and steps[-1][0]==float(stock['T'])
    assert all(t>0 and h>0 for t,h in steps)
    # Explicitly carry the measured flags, never use the stock outcome to gate a new run.
    measured=dict(stock,ok=row['completed'],stall=row['stalled'],t=row['t'],final=row['final'],
                  clamps=row['floor_clamps'],hits=row['floor_hits'],pc12=row['iterations_max_exceeded'])
    hy,L=measure(measured)
    delta=hy-y2[1]
    frac=hy/y2[1]-1
    replay=math.fsum(dt*w*torque(e-dt+dt*h-math.pi/2,m) for e,dt in steps for h,w in zip(H,W))/total-1
    n=int(row['passages'])
    ends=[e for e,h in steps]
    phases=[]
    for j in range(128):
        t=(j+.5)*math.pi
        e,h=steps[bisect.bisect_left(ends,t)]
        phases.append(cmath.exp(2j*math.pi*(1+(t-e)/h)))
    row.update(frac=frac,absfrac=abs(frac),replay=replay,miss=abs(replay-frac),drift=L,
               length=float(row['hsum'])/n/math.sin(.02) if n else math.nan,
               lock=math.hypot(float(row['sin']),float(row['cos']))/n if n else math.nan,
               nominal_lock=abs(sum(phases))/128,transfer=hy,delta_transfer=delta,
               abs_delta_transfer=abs(delta),resolved=int(abs(delta)>max(1e-15,10*row['reference_gap'])))
    if mode=='PAIRWISE':row['stock_final_match']=int(row['final']==stock['final'])
    return row

def run(repeat):
    assert ARCHIVE.read_bytes()==Path('../session10_multiscale/data/exchange.csv').read_bytes()
    data=read(ARCHIVE)
    file='weak_torque_relprs_repeat.csv' if repeat else 'weak_torque_matched_4modes.csv'
    with open(file,'w',newline='') as f:
        w=csv.DictWriter(f,HEADER,lineterminator='\n');w.writeheader()
        for S in SCALES:
            sel=[r for r in data if r['kind']=='exchange' and float(r['param'])==S and r['periods']=='64']
            stocks=[r for r in sel if r['name']=='stock']
            assert len(stocks)==8 and {int(r['seed']) for r in stocks}==set(range(8))
            refs={}
            for s in stocks:
                a,b=[next(r for r in sel if r['name']==key and r['seed']==s['seed']) for key in ('ref1','ref2')]
                refs[s['seed']]=(check_ref(a,s),(b['index'],check_ref(b,s)))
            total=exact(float(stocks[0]['initial'].split()[7]))*64
            for mode in (('RELPRS',) if repeat else MODES):
                for s in stocks:
                    w.writerow(integrate(s,mode,S,*refs[s['seed']],total))
                    f.flush()
                print(file,int(S),mode,flush=True)
if __name__=='__main__':
    run(False)
    run(True)
