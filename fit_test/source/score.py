"""On which fitted surface does each held-out mark land?
A ladder is a row of marks on neighbouring sheets of one slice, with known winding steps between them. Each mark gets the winding whose
fitted surface passes closest to it (at most 10 voxels away). A pair of neighbouring marks is right when both marks land on a surface and
the two surfaces are as many windings apart, in the right direction, as the marks say. Marks that land nowhere count as wrong, so
both fits are scored on exactly the same pairs. One direction sign for a whole fit, not one per ladder."""
import json, sys
import numpy as np
from scipy.spatial import cKDTree
Z0, Z1, REACH = 8500, 9500, 10.0

def ladders(path):
    P, W, L = [], [], []
    for c in json.load(open(path))["collections"].values():
        p = sorted((q for q in c["points"].values() if q.get("wind_a") is not None), key=lambda q: q["wind_a"])
        if len(p) < 2: continue
        z = np.array([q["p"][2] for q in p])
        if np.ptp(z) > 2 or not Z0 + 20 <= z.mean() < Z1 - 20: continue
        P += [q["p"] for q in p]; W += [q["wind_a"] for q in p]; L += [L[-1] + 1 if L else 0] * len(p)
    return np.array(P, float), np.array(W, float), np.array(L)

def tri_dist(p, a, b, c):
    """distance from points p to triangles abc (all n x 3)"""
    ab, ac, ap = b - a, c - a, p - a; d = lambda u, v: (u * v).sum(-1); d1, d2, d3, d4, d5, d6 = d(ab, ap), d(ac, ap), d(ab, p - b), d(ac, p - b), d(ab, p - c), d(ac, p - c)
    seg = lambda s, e: np.linalg.norm(p - s - np.clip(d(p - s, e) / np.maximum(d(e, e), 1e-9), 0, 1)[:, None] * e, axis=-1)
    out = np.minimum(np.minimum(seg(a, ab), seg(a, ac)), seg(b, c - b)); va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    inside = (va >= 0) & (vb >= 0) & (vc >= 0) & (va + vb + vc > 1e-9); n = np.cross(ab, ac); h = np.abs(d(ap, n)) / np.maximum(np.linalg.norm(n, axis=-1), 1e-9); return np.where(inside, h, out)

def land(grids, P):
    """-> winding (nan = no surface within reach) and distance for each mark; grids: {'w010': 3 x rows x cols}, -1 where empty"""
    V, I = [], []
    for k in sorted(grids):
        g = grids[k]; r, c = np.nonzero((g[0] > 0) & (g[2] > Z0 - 60) & (g[2] < Z1 + 60)); V.append(g[:, r, c].T); I.append(np.c_[np.full(len(r), int(k[1:])), r, c])
    V, I = np.concatenate(V).astype(float), np.concatenate(I); near = cKDTree(V).query_ball_point(P, 40, workers=-1); m = np.repeat(np.arange(len(P)), [len(x) for x in near]); v = np.concatenate([np.asarray(x, int) for x in near])
    dist = np.linalg.norm(V[v] - P[m], axis=1); o = np.lexsort((dist, I[v, 0], m)); m, v, dist = m[o], v[o], dist[o]; f = np.r_[True, (np.diff(m) != 0) | (np.diff(I[v, 0]) != 0)]; m, v, dist = m[f], v[f], dist[f]
    best = dist.copy()                                                            # nearest node of each nearby winding, then the triangles around it
    for w in np.unique(I[v, 0]):
        q = np.flatnonzero(I[v, 0] == w); g = grids[f"w{w:03d}"].astype(float); g = np.where(g[:1] > 0, g, np.nan)
        for dr in range(-2, 2):
            for dc in range(-2, 2):
                r, c = I[v[q], 1] + dr, I[v[q], 2] + dc; ok = (r >= 0) & (c >= 0) & (r + 1 < g.shape[1]) & (c + 1 < g.shape[2]); qq, r, c = q[ok], r[ok], c[ok]
                A, B, C, D = (g[:, r + i, c + j].T for i, j in ((0, 0), (0, 1), (1, 0), (1, 1)))
                for t in ((A, B, C), (D, B, C)): best[qq] = np.fmin(best[qq], tri_dist(P[m[qq]], *t))
    o = np.lexsort((best, m)); m, v, best = m[o], v[o], best[o]; f = np.r_[True, np.diff(m) != 0]; wind, d = np.full(len(P), np.nan), np.full(len(P), np.inf); k = best[f] < REACH; wind[m[f][k]] = I[v[f][k], 0]; d[m[f]] = best[f]; return wind, d

def land2(grids, P):
    """as land(), but winding plus the share of the turn already done"""
    w, d = land(grids, P); f = np.full(len(P), np.nan)
    for k in np.unique(w[np.isfinite(w)]):
        g = grids[f"w{int(k):03d}"]; r, c = np.nonzero(g[0] > 0); q = np.flatnonzero(w == k); _, j = cKDTree(g[:, r, c].T).query(P[q]); f[q] = k + (c[j] + .5) / g.shape[2]
    return f, d

def pairs(wind, W, L):
    i = np.flatnonzero(L[1:] == L[:-1]); dv, dw = wind[i + 1] - wind[i], W[i + 1] - W[i]; s = 1 if (dv == dw).sum() >= (dv == -dw).sum() else -1; right = np.nan_to_num(s * dv, nan=1e9) == dw; both = np.isfinite(dv); return i, right, both, s

def blocks(P, i, sectors=12):
    """slice x direction sector: neighbouring ladders share their mistakes, so whole blocks are redrawn"""
    c = P[:, :2].mean(0); a = np.arctan2(*(P[i, :2] - c).T); return np.unique(np.c_[np.round(P[i, 2] / 16), np.floor((a + np.pi) / (2 * np.pi) * sectors)], axis=0, return_inverse=True)[1].ravel()

def compare(R, P, i, n=4000, seed=1):
    """R: {name: right (bool per pair)}; share wrong and 95 % range for each, and for the difference first minus second"""
    b = blocks(P, i); k = b.max() + 1; N = np.bincount(b, minlength=k); E = {a: np.bincount(b, ~r, minlength=k) for a, r in R.items()}; draw = np.random.default_rng(seed).integers(0, k, (n, k)); S = {a: e[draw].sum(1) / N[draw].sum(1) * 100 for a, e in E.items()}
    q = lambda x: [round(float(t), 2) for t in np.percentile(x, (2.5, 97.5))]; out = {a: dict(wrong=round(100 * float((~R[a]).mean()), 2), range=q(S[a])) for a in R}; a = list(R)
    if len(a) == 2: out["difference"] = dict(points=round(100 * float((~R[a[0]]).mean() - (~R[a[1]]).mean()), 2), range=q(S[a[0]] - S[a[1]]))
    return out

if __name__ == "__main__":
    P, W, L = ladders(sys.argv[1]); print(len(P), "marks,", L[-1] + 1, "ladders"); R = {}; import time
    for f in sys.argv[2:]:
        t = time.time(); g = np.load(f); w, d = land({k: g[k] for k in g.files}, P); i, r, both, s = pairs(w, W, L); R[f] = r
        # their way: only pairs with both marks on a surface, and the best sign for each ladder
        dv, dw = w[i + 1] - w[i], W[i + 1] - W[i]; Li = L[i]; sg = np.array([np.sign(np.nanmedian(dv[Li == l])) if both[Li == l].any() else 1 for l in range(L[-1] + 1)]); sg[sg == 0] = 1
        print(f, f"wrong {100 * (~r).mean():.2f} % of {len(r)} pairs, sign {s}, marks on a surface {100 * np.isfinite(w).mean():.1f} %, their count {100 * (sg[Li] * dv != dw)[both].mean():.2f} % of {both.sum()}, {time.time() - t:.0f} s")
    for a in list(R)[1:]: print(a, compare({a: R[a], sys.argv[2]: R[sys.argv[2]]}, P, i))
