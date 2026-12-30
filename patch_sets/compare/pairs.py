#!/usr/bin/env python3
"""How often does a traced surface leave its sheet, with the ATLAS patches as the ruler.  Own code, written from the definition that the
"traced papyrus sheets" release gives for its own check, so that the numbers can be set side by side:
  points of a surface straight above an ATLAS patch (within 40 voxels, less than 4 voxels to the side); a pair = two such points of one surface,
  30 to 160 voxels apart, the first one on the patch (within 6 voxels); wrong = the height above the patch differs by more than 12 voxels.
At most 400 random pairs for each surface and patch.  ATLAS patches have mistakes too, so the numbers are for comparing sets, not error rates.
  pairs.py ATLASDIR OUT.npz DIR [DIR ...] [--min-area=80000] [--planted]      one set of tifxyz folders;  pairs.py compare A.npz B.npz ...   (no code of the other release is used)"""
import sys, os, glob, json, zlib
import numpy as np, cv2
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
cv2.setNumThreads(1)
rd = lambda p: cv2.imread(p, cv2.IMREAD_UNCHANGED)
def atlas(d):
    x, y, z = (rd(f'{d}/{c}.tif').astype(np.float64) for c in 'xyz'); m = (rd(f'{d}/mask.tif') > 0) & (z >= 0)
    g = np.stack([z, y, x], -1)[::2, ::2]; m = m[::2, ::2]; f = np.where(m[..., None], g, np.nan)          # one node every 4 voxels
    n = np.full_like(f, np.nan); n[1:-1, 1:-1] = np.cross(f[2:, 1:-1] - f[:-2, 1:-1], f[1:-1, 2:] - f[1:-1, :-2]); n /= np.linalg.norm(n, axis=-1, keepdims=True)
    k = np.isfinite(n).all(-1); return g[k].astype(np.float32), n[k].astype(np.float32)
PLANT = '--planted' in sys.argv          # fake control: a random half of every surface is moved 12 to 25 voxels along its own normal
MIN = next((float(a.split('=')[1]) for a in sys.argv if a.startswith('--min-area=')), 0)          # in square voxels, for sets whose meta.json gives area_vx2
sys.argv = [a for a in sys.argv if not a.startswith('--')]
def plant(g, v, seed):
    r = np.random.default_rng(seed); f = np.where(v[..., None], g, np.nan); n = np.cross(np.gradient(f, axis=0), np.gradient(f, axis=1)); L = np.linalg.norm(n, axis=-1, keepdims=True); n = np.where(np.isfinite(L) & (L > 0), n / np.where(L > 0, L, 1), 0)
    a = r.uniform(0, 2 * np.pi); R, C = np.nonzero(v); t = (R - np.median(R)) * np.sin(a) + (C - np.median(C)) * np.cos(a); k = t > 0; h = g.copy(); h[R[k], C[k]] += (r.uniform(12, 25) * r.choice([-1, 1]) * n[R[k], C[k]]).astype(np.float32); return h
def surface(d):
    """points every 4 voxels or so, by bilinear interpolation inside complete cells"""
    m = json.load(open(f'{d}/meta.json'))
    if MIN and m.get('area_vx2', MIN) < MIN: return np.zeros((0, 3), np.float32)
    x, y, z = (rd(f'{d}/{c}.tif') for c in 'xyz'); g = np.stack([z, y, x], -1).astype(np.float32); v = (z >= 0) & (x >= 0); s = m['scale'][0]; f = max(1, round(1 / s / 4))
    if PLANT and min(v.shape) > 1: g = plant(g, v, zlib.crc32(os.path.basename(d.rstrip('/')).encode()))
    if f == 1: return g[v]
    q = v[:-1, :-1] & v[1:, :-1] & v[:-1, 1:] & v[1:, 1:]; r, c = np.nonzero(q); t = np.arange(f) / f; a, b = (w.ravel()[:, None, None].astype(np.float32) for w in np.meshgrid(t, t, indexing='ij'))
    return ((1-a)*(1-b)*g[r, c] + a*(1-b)*g[r+1, c] + (1-a)*b*g[r, c+1] + a*b*g[r+1, c+1]).reshape(-1, 3)
def load(dirs, boxes, keep=.5):
    D = sorted(p for d in dirs for p in glob.glob(d + '/*/') if os.path.exists(p + 'meta.json')); occ = np.zeros(tuple((boxes[:, 1].max(0) // 64 + 2).astype(int)), bool)
    for lo, hi in boxes: occ[tuple(slice(int(max(a, 0)) // 64, int(b) // 64 + 1) for a, b in zip(lo, hi))] = True
    def one(a):
        i, d = a
        p = surface(d); k = (np.maximum(p, 0) // 64).astype(np.int64); m = (k < occ.shape).all(1); m[m] = occ[tuple(k[m].T)]; p = p[m]; r = np.random.default_rng(i).random(len(p)) < keep; return p[r]
    with ThreadPoolExecutor(3) as ex: L = list(ex.map(one, enumerate(D)))
    P = np.concatenate(L); I = np.repeat(np.arange(len(L), dtype=np.int32), [len(x) for x in L]); b = (np.maximum(P, 0) // 64).astype(np.int64); key = b[:, 0] << 40 | b[:, 1] << 20 | b[:, 2]; o = np.argsort(key, kind='stable'); key = key[o]
    u, s = np.unique(key, return_index=True); return D, P[o], I[o], dict(zip(u.tolist(), zip(s.tolist(), np.r_[s[1:], len(key)].tolist())))
def score(S, A, seed):
    D, P, I, B = S; X, N = A; lo, hi = np.maximum(X.min(0) - 40, 0).astype(int) // 64, (X.max(0) + 40).astype(int) // 64
    J = [np.arange(*B[k]) for a in range(lo[0], hi[0]+1) for b in range(lo[1], hi[1]+1) for c in range(lo[2], hi[2]+1) if (k := a << 40 | b << 20 | c) in B]
    if not J: return []
    j = np.concatenate(J); p, sid = P[j], I[j]; dist, i = cKDTree(X).query(p, distance_upper_bound=40.); k = np.isfinite(dist); p, sid, i = p[k], sid[k], i[k]; e = p - X[i]; h = (e * N[i]).sum(1); w = np.linalg.norm(e - h[:, None] * N[i], axis=1); k = w < 4; p, sid, h = p[k], sid[k], h[k]
    o = np.argsort(sid, kind='stable'); p, sid, h = p[o], sid[o], h[o]; rng = np.random.default_rng(seed); out = []
    for u, s, c in zip(*np.unique(sid, return_index=True, return_counts=True)):
        hh = h[s:s+c]; on = np.nonzero(np.abs(hh) < 6)[0]
        if len(on) < 30: continue
        a, b = rng.choice(on, 400), rng.integers(0, c, 400); r = np.linalg.norm(p[s + a] - p[s + b], axis=1); m = (r > 30) & (r < 160); out.append((int(u), int((np.abs(hh[a] - hh[b])[m] > 12).sum()), int(m.sum()), int(c), int(len(on)), float((np.abs(hh) > 12).mean())))
    return out
def summary(e, W, n, of):
    rng = np.random.default_rng(0); i = rng.integers(0, len(e), (3000, len(e))); b = e[i, 0].sum(1) / np.maximum(e[i, 1].sum(1), 1)
    return dict(surfaces=n, overlaps=len(W), atlas_patches=int((e[:, 1] > 0).sum()), of=of, pairs=int(e[:, 1].sum()), wrong=round(float(100 * e[:, 0].sum() / e[:, 1].sum()), 2), ci=[round(100 * float(np.percentile(b, q)), 2) for q in (2.5, 97.5)],
                overlaps_over_5pc=round(100 * float(np.mean([q[1] > .05 * q[2] for q in W if q[2] > 50])), 1))
def compare(x, y):
    g = (x[:, 1] >= 200) & (y[:, 1] >= 200); x, y = x[g], y[g]; i = np.random.default_rng(1).integers(0, g.sum(), (3000, int(g.sum()))); f = lambda v: v[i, 0].sum(1) / v[i, 1].sum(1); d = f(x) - f(y)
    return dict(atlas_patches=int(g.sum()), first=round(float(100 * x[:, 0].sum() / x[:, 1].sum()), 2), second=round(float(100 * y[:, 0].sum() / y[:, 1].sum()), 2), difference=[round(100 * float(np.percentile(d, q)), 2) for q in (2.5, 97.5)])
if __name__ == '__main__':
    if sys.argv[1] == 'compare':                                     # pairs.py compare A.npz B.npz ...   every later one against the first
        L = [(os.path.basename(p)[:-4], np.load(p)['e']) for p in sys.argv[2:]]
        for n, e in L[1:]: print(f'{L[0][0]} against {n}, same places:', compare(L[0][1], e))
        sys.exit()
    atl, out, *dirs = sys.argv[1:]                                    # pairs.py ATLASDIR OUT.npz DIR [DIR ...]
    A = [(os.path.basename(d[:-1]), *atlas(d)) for d in sorted(glob.glob(atl + '/*/'))]; A = [a for a in A if len(a[1]) > 500]; box = np.array([[a[1].min(0) - 40, a[1].max(0) + 40] for a in A])
    S = load(dirs, box)
    with ThreadPoolExecutor(3) as ex: Q = list(ex.map(lambda t: score(S, t[1][1:], t[0]), enumerate(A)))
    e = np.array([[sum(q[1] for q in o), sum(q[2] for q in o)] for o in Q]); W = [q for o in Q for q in o]; R = summary(e, W, len(S[0]), len(A)); np.savez(out, e=e, names=[a[0] for a in A], overlaps=np.array([(i, *q) for i, o in enumerate(Q) for q in o])); print(os.path.basename(out)[:-4], R)
