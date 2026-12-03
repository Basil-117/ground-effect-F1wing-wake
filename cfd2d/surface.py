"""Surface data on the wing for one finished case: Cp, skin friction Cf, y+ and the separation point.

Usage:  python3 surface.py <case> [time]          (default: latest time)
Writes  <case>/surface_<time>.txt  with one row per wall face, sorted along the chord on each surface:
    surface  x_c  y_c  Cp  Cf  yplus
  surface  suction (lower, faces the ground) | pressure (upper) | base (blunt trailing edge)
  Cp       p / (0.5 U_inf^2), static pressure from the wall-adjacent cell (zeroGradient wall), reference U_inf
           (in a wake run, divide by q_wing/q_inf to compare shapes at equal local dynamic pressure)
  Cf       tau_w / (0.5 U_inf^2), SIGNED: + where the near-wall flow moves downstream (+x), - where it is reversed
  yplus    u_tau * d / nu at the centre of the wall-adjacent cell
Wall shear is computed as OpenFOAM's wallShearStress does: tau_w = (nu + nut_wall) * |U_t,P| / d_P, with nut_wall
the wall-function value on the wing patch (nutUSpaldingWallFunction), U_t,P the tangential velocity of the
wall-adjacent cell and d_P its centre-to-wall distance.
Prints one summary line:  x_sep_c=... (first reversal on the suction side downstream of x/c 0.3; 1.000 = attached)
                          yplus_max=... yplus_mean=... Cf_min_suction=..."""
import sys, os, re, numpy as np
case = sys.argv[1]; U_INF, C, NU = 30.0, 0.2234, 1.5e-5
def body(path):
    t = open(path).read(); t = re.sub(r'/\*.*?\*/', '', t, flags=re.S); t = re.sub(r'//.*', '', t)
    return t[t.index('}', t.index('FoamFile')) + 1:]
def lst(t, start=0):
    m = re.search(r'(\d+)\s*\(', t[start:]); i = start + m.end(); depth = 1; j = i
    while depth: j += 1; depth += {'(': 1, ')': -1}.get(t[j], 0)
    return t[i:j]
times = sorted([d for d in os.listdir(case) if re.fullmatch(r'\d+(\.\d+)?', d) and d != '0'], key=float)
tm = sys.argv[2] if len(sys.argv) > 2 else times[-1]
pm = os.path.join(case, 'constant/polyMesh')
P = np.array([list(map(float, p.split())) for p in re.findall(r'\(([^()]+)\)', lst(body(pm + '/points')))])
F = [list(map(int, f.split())) for f in re.findall(r'\d+\s*\(([^()]+)\)', lst(body(pm + '/faces')))]
own = np.array(lst(body(pm + '/owner')).split(), int)
b = body(pm + '/boundary'); blk = re.search(r'\bwing\s*\{([^}]*)\}', b).group(1)
n = int(re.search(r'nFaces\s+(\d+)', blk).group(1)); st = int(re.search(r'startFace\s+(\d+)', blk).group(1))
# face centres and area vectors (all faces: needed for the wall cells' centres)
def face_geo(idx):
    v = P[F[idx]]; a = np.zeros(3)
    for i in range(1, len(v) - 1): a += 0.5 * np.cross(v[i] - v[0], v[i + 1] - v[0])
    return v.mean(0), a
wall = range(st, st + n); wc, wn = zip(*[face_geo(i) for i in wall]); wc = np.array(wc); wn = np.array(wn)
nhat = wn / np.linalg.norm(wn, axis=1)[:, None]                 # points out of the fluid, i.e. into the wing
cells = own[st:st + n]
# centre of each wall-adjacent cell = mean of its face centres
cellset = set(cells.tolist()); acc = {c: [] for c in cellset}
nb = np.array(lst(body(pm + '/neighbour')).split(), int)
for fi in range(len(F)):
    o = own[fi]
    if o in acc: acc[o].append(fi)
    if fi < len(nb) and nb[fi] in acc: acc[nb[fi]].append(fi)
cc = {c: np.mean([P[F[f]].mean(0) for f in fs], 0) for c, fs in acc.items()}
CC = np.array([cc[c] for c in cells])
# fields
def internal(name, vector):
    t = body(os.path.join(case, tm, name)); s = lst(t, t.index('internalField'))
    return np.array([list(map(float, x.split())) for x in re.findall(r'\(([^()]+)\)', s)]) if vector else np.array(s.split(), float)
U = internal('U', True)[cells]; p = internal('p', False)[cells]
tn = body(os.path.join(case, tm, 'nut')); wb = tn[tn.index('wing', tn.index('boundaryField')):]
m = re.match(r'wing\s*\{(.*?)\}', wb, re.S).group(1)
if 'nonuniform' in m: nutw = np.array(lst(m, m.index('nonuniform')).split(), float)
else: nutw = np.full(n, float(re.search(r'uniform\s+([-0-9.eE+]+)', m).group(1)))
# wall shear, y+
d = np.abs(((wc - CC) * nhat).sum(1))
Ut = U - (U * nhat).sum(1)[:, None] * nhat
tau = (NU + nutw) * np.linalg.norm(Ut, axis=1) / d
sign = np.sign(Ut[:, 0]); sign[sign == 0] = 1
q = 0.5 * U_INF ** 2
Cp, Cf, yp = p / q, sign * tau / q, np.sqrt(tau) * d / NU
# surfaces: inward normal up (n_y > 0) = lower/suction surface; blunt base where the normal is streamwise
surf = np.where(np.abs(nhat[:, 0]) > 0.9, 'base', np.where(nhat[:, 1] > 0, 'suction', 'pressure'))
x_le = P[:, 0].min() if False else wc[:, 0].min()
xc = (wc[:, 0] - wc[:, 0].min()) / C; yc = wc[:, 1] / C
# keep one face per edge (the case is one cell thick, each wall edge is one face)
rows = []
for s in ('suction', 'pressure', 'base'):
    k = np.where(surf == s)[0]; k = k[np.argsort(xc[k] if s != 'base' else yc[k])]
    rows += [(s, xc[i], yc[i], Cp[i], Cf[i], yp[i]) for i in k]
out = os.path.join(case, f'surface_{tm}.txt')
with open(out, 'w') as f:
    f.write(f"# case {os.path.basename(os.path.abspath(case))}, iteration {tm}; U_inf {U_INF} m/s, c {C} m, nu {NU} m2/s\n")
    f.write("# Cp = p/(0.5 U_inf^2); Cf = signed tau_w/(0.5 U_inf^2), + = downstream near-wall flow; yplus at the first cell centre\n")
    f.write("surface x_c y_c Cp Cf yplus\n")
    for r in rows: f.write(f"{r[0]} {r[1]:.5f} {r[2]:.5f} {r[3]:.5f} {r[4]:.6f} {r[5]:.3f}\n")
ks = np.where(surf == 'suction')[0]; ks = ks[np.argsort(xc[ks])]
rev = [i for i in ks if xc[i] > 0.3 and Cf[i] < 0]
xsep = xc[rev[0]] if rev else 1.0
print(f"{tm} x_sep_c={xsep:.3f} yplus_max={yp.max():.2f} yplus_mean={yp.mean():.2f} Cf_min_suction={Cf[ks].min():.5f} faces={n} -> {out}")
