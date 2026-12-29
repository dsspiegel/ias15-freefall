# Exact-state observables and first-order replay from validation/weak_torque/analyze.py.
import math
from fractions import Fraction as F
ROT = (.41, .23, .57)
def yaxis(seed):
    """Second column of the rotation matrix for rotation vector seed*ROT."""
    w = [seed * c for c in ROT]; a = math.sqrt(sum(c * c for c in w))
    if a == 0: return (0., 1., 0.)
    k = [c / a for c in w]; s, c = math.sin(a), math.cos(a)
    return (-k[2] * s + k[0] * k[1] * (1 - c), c + k[1] ** 2 * (1 - c), k[0] * s + k[2] * k[1] * (1 - c))
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
def measure(r):
    """Change of planet 1's heliocentric specific angular momentum along rotated y, and relative drift of the total."""
    assert r['ok'] == '1' and r['stall'] == '0' and float(r['t']) == float(r['T']) and r['clamps'] == r['hits'] == r['pc12'] == '0'
    u = [F(float(x)) for x in r['initial'].split()]; v = [F(float(x)) for x in r['final'].split()]
    m = u[0::7]
    A = [u[7*i+1:7*i+7] for i in range(3)]; B = [v[6*i:6*i+6] for i in range(3)]
    n = [F(x) for x in yaxis(float(r['seed']))]
    def h(X):
        d = [p - q for p, q in zip(X[1], X[0])]; return sum(a*b for a, b in zip(cross(d[:3], d[3:]), n))
    def L(X): return [sum(c) for c in zip(*[[m[i]*c for c in cross(X[i][:3], X[i][3:])] for i in range(3)])]
    L0, L1 = L(A), L(B)
    norm = lambda q: math.sqrt(sum(float(c)**2 for c in q))
    return float(h(B) - h(A)), norm([a - b for a, b in zip(L1, L0)]) / norm(L0)
def radau():
    """Eight left-Radau nodes on [0,1] (IAS15 spacings) and weights from moment equations in rational arithmetic."""
    h = [F(x) for x in ('0', '0.0562625605369221464656521910318', '0.180240691736892364987579942780', '0.352624717113169637373907769648',
        '0.547153626330555383001448554766', '0.734210177215410531523210605558', '0.885320946839095768090359771030', '0.977520613561287501891174488626')]
    w = []
    for i in range(8):
        p = [F(1)]
        for j in range(8):
            if j != i:
                q = [F(0)] * (len(p) + 1)
                for k, c in enumerate(p): q[k+1] += c / (h[i]-h[j]); q[k] -= c * h[j] / (h[i]-h[j])
                p = q
        w.append(float(sum(c / (k+1) for k, c in enumerate(p))))
    return [float(x) for x in h], w
H, W = radau()
d = .04; b2 = 2 * math.sin(d/2)**2
def torque(t, m): return -.5*m*(math.sin(2*t) + math.sin(d)) * ((b2 + 2*math.sin(t)**2)**-1.5 - 1)
def exact(m):
    """One orbit of the first-order torque: composite Simpson, two resolutions."""
    def simpson(n):
        a, k = -math.pi/2, math.pi / n   # even part has period pi; odd part integrates to zero
        return 2 * k/3 * math.fsum((1 if i in (0, n) else 4 if i % 2 else 2) * torque(a + i*k, m) for i in range(n+1))
    x, y = simpson(20000), simpson(40000); assert abs(x/y - 1) < 1e-10; return y
