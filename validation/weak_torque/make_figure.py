"""Draw transfer_vs_total_L.svg (panels side by side) and transfer_vs_total_L_narrow.svg (stacked, for phones)
from figure_points.csv, written by analyze.py. Two panels, separate scales. Standard library only."""
import csv, os
from statistics import median
os.chdir(os.path.dirname(os.path.abspath(__file__)))
P = list(csv.DictReader(open('figure_points.csv')))
X = {'1': 84, '8': 186, '64': 288}; TOP, BOT = 62, 262
INK, MUTE, GRID, MARK = '#0f172a', '#475569', '#e2e8f0', '#0f766e'
o = []
def t(x, y, s, size=13, fill=INK, anchor='middle', weight=400, extra=''): o.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" font-weight="{weight}"{extra}>{s}</text>')
def panel(x0, y0, title, sub, key, scale, lo, hi, ticks, fmt, unit, lab):
    y = lambda v: BOT - (v - lo) / (hi - lo) * (BOT - TOP)
    o.append(f'<g transform="translate({x0},{y0})">')
    t(50, 20, title, 15, INK, 'start', 700); t(50, 39, sub, 12.5, MUTE, 'start')
    for v in ticks:
        o.append(f'<line x1="50" x2="345" y1="{y(v):.1f}" y2="{y(v):.1f}" stroke="{"#64748b" if v == 0 else GRID}" stroke-width="1"/>'); t(43, y(v) + 4.5, fmt(v), 12.5, MUTE, 'end')
    for N, x in X.items():
        z = [r for r in P if r['orbits'] == N]; assert len(z) == 8
        v = [float(r[key]) * scale for r in z]; assert all(lo <= q <= hi for q in v)
        for i, (r, q) in enumerate(zip(z, v)):
            o.append(f'<circle cx="{x - 17.5 + 5*i}" cy="{y(q):.1f}" r="4" fill="{MARK}" fill-opacity="0.55" stroke="#fff" stroke-width="1"><title>{N} orbit{"s" if N != "1" else ""}, variant {r["variant"]}: {q:.2f}{unit}</title></circle>')
        m = median(v); o.append(f'<line x1="{x-23}" x2="{x+23}" y1="{y(m):.1f}" y2="{y(m):.1f}" stroke="{INK}" stroke-width="2"/>')
        t(x + 26, y(m) + 4.5, lab(m), 12.5, INK, 'start', 600); t(x, BOT + 20, N, 13)
    t(195, BOT + 39, 'Orbits', 12.5, MUTE); o.append('</g>')
neg = lambda s: s.replace('-', '&#8722;')
def draw(second):
    o.clear()
    panel(0, 0, 'Error in angular momentum transfer', 'Percent of the reference transfer', 'signed_error_percent', 1, -10, 2, [-10, -8, -6, -4, -2, 0, 2], lambda v: neg(f'{v}%'), '%', lambda m: neg(f'{m:.1f}%'))
    panel(*second, 'Drift in total angular momentum', 'Fraction of the total, in units of 10<tspan dy="-4" font-size="9.5">&#8722;16</tspan>', 'total_L_relative_drift', 1e16, 0, 10, [0, 2, 4, 6, 8, 10], lambda v: str(v), ' × 10⁻¹⁶', lambda m: f'{m:.1f}')
med = lambda N, k: median(float(r[k]) for r in P if r['orbits'] == N)
desc = ('Two panels with separate scales, frozen PAIRWISE, one physical system run as 8 numerical variants. Left, median signed error in angular momentum transfer: '
  + ', '.join(f'{med(N, "signed_error_percent"):.1f} percent at {N} orbit{"s" if N != "1" else ""}' for N in X) + '. Right, median relative drift in total angular momentum: '
  + ', '.join(f'{med(N, "total_L_relative_drift")*1e16:.1f}e-16 at {N}' for N in X) + '.')
for name, w, h, second in (('transfer_vs_total_L.svg', 730, 310, (375, 0)), ('transfer_vs_total_L_narrow.svg', 365, 630, (0, 320))):
    draw(second)
    open(name, 'w').write(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" role="img" aria-labelledby="wt-title wt-desc" font-family="system-ui,-apple-system,Segoe UI,sans-serif"><title id="wt-title">Transfer error and total angular momentum drift, frozen PAIRWISE</title><desc id="wt-desc">{desc}</desc>'
        f'<rect width="{w}" height="{h}" fill="#fff"/>' + '\n'.join(o) + '</svg>\n')
