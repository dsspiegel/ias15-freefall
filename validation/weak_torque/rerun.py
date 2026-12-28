"""Repeat every archived run from its stored initial state and settings, and compare with the archived row.
Usage: python3 rerun.py [workers]   (after build.sh). Guards are in src/run.c. Exact agreement needs the same compiler and CPU."""
import csv, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
os.chdir(os.path.dirname(os.path.abspath(__file__)))
WORKERS = int(sys.argv[1]) if len(sys.argv) > 1 else 2
labels = 'ok rc stall t sec calls accepted rejected clamps hits pc12 pairs checks oracle steps tz0 tz1 tz2 h16 maxh'.split()
rows = [(f, r) for f in ('exchange', 'detune', 'bracket') for r in csv.DictReader(open(f'data/{f}.csv'))]
def work(part):
    p = subprocess.Popen(['build/run'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True); out = []
    for f, r in part:
        state = r['initial'].split()
        print(len(state)//7, r['p'], r['b'], r['eps'], r['dt'], r['floor'], r['T'], 1, r['initial'], file=p.stdin, flush=True)
        a = p.stdout.readline().split(); new = dict(zip(labels, a)); final = a[len(labels):-5]
        done = new['ok'] == '1' and float(new['t']) == float(r['T']) and new['clamps'] == new['hits'] == '0'
        same = all(new[k] == r[k] for k in ('calls', 'accepted', 'rejected', 'pc12')) and [float(x) for x in final] == [float(x) for x in r['final'].split()]
        out.append((f, r['name'], done, same, f"{f} index {r['index']} {r['name']}: stopped by guard={new['stall']} steps={new['steps']} seconds={float(new['sec']):.1f} floor={new['clamps']}/{new['hits']}"))
    p.stdin.close(); p.wait(); return out
t = time.time(); chunks = [rows[i:i+40] for i in range(0, len(rows), 40)]; res = []
with ThreadPoolExecutor(WORKERS) as ex:
    for c in ex.map(work, chunks):
        res += c; e = time.time() - t; print(f'{len(res)}/{len(rows)} elapsed {e:.0f}s ETA {e*(len(rows)-len(res))/len(res):.0f}s', flush=True)
for f in ('exchange', 'detune', 'bracket'):
    z = [r for r in res if r[0] == f]; print(f, 'runs', len(z), 'completed without floor hits', sum(r[2] for r in z), 'identical to archive', sum(r[3] for r in z))
for r in res:
    if not (r[2] and r[3]): print('NOT REPRODUCED' if r[2] else 'INCOMPLETE', r[4])
sys.exit(not all(r[2] for r in res))
