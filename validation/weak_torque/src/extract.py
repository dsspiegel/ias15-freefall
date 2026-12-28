"""Copy the published subset out of the full study. No integrations.
Usage: python3 src/extract.py /path/to/session10_multiscale   (run in validation/weak_torque)"""
import csv, gzip, sys
S = sys.argv[1] + '/data/'
rows = list(csv.reader(open(S + 'detune.csv', newline='')))
n = rows[0].index('name')
with open('data/detune.csv', 'w', newline='') as f:   # drop only the geometric cap, see README
    csv.writer(f).writerows([rows[0]] + [r for r in rows[1:] if r[n] != 'cap'])
keep = {r['index'] for r in csv.DictReader(open(S + 'exchange.csv')) if r['name'] == 'stock' and float(r['param']) == 1e7}
with gzip.open(S + 'times.csv.gz', 'rt') as f, open('data/step_times.csv.gz', 'wb') as raw:
    with gzip.GzipFile(fileobj=raw, mode='wb', mtime=0, filename='') as g:
        g.write(next(f).encode())
        for line in f:
            if line.split(',', 1)[0] in keep:
                g.write(line.encode())
