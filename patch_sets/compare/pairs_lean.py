#!/usr/bin/env python3
"""pairs.py for sets that do not fit into memory: the same points, formulas and random numbers, but the points go to disk first and one region (a group of ATLAS patches in order of depth) is read back at a time.
  pairs_lean.py ATLASDIR OUT.npz TMPDIR DIR [DIR ...] [--min-area=80000] [--planted] [--groups=24]"""
import sys, os, glob, resource, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); G = next((int(a.split('=')[1]) for a in sys.argv if a.startswith('--groups=')), 24); sys.argv = [a for a in sys.argv if not a.startswith('--groups=')]
import pairs as M
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
atl, out, tmp, *dirs = sys.argv[1:]; os.makedirs(tmp, exist_ok=True)
A = [(os.path.basename(d[:-1]), *M.atlas(d)) for d in sorted(glob.glob(atl + '/*/'))]; A = [a for a in A if len(a[1]) > 500]; box = np.array([[a[1].min(0) - 40, a[1].max(0) + 40] for a in A])
D = sorted(p for d in dirs for p in glob.glob(d + '/*/') if os.path.exists(p + 'meta.json')); shape = tuple((box[:, 1].max(0) // 64 + 2).astype(int)); part = np.array_split(np.argsort(box[:, 0, 0], kind='stable'), G)
def mark(boxes):
    o = np.zeros(shape, bool)
    for lo, hi in boxes: o[tuple(slice(int(max(a, 0)) // 64, int(b) // 64 + 1) for a, b in zip(lo, hi))] = True
    return o
occ = mark(box); og = [mark(box[p]) for p in part]
def one(a):                                                      # as in pairs.load, then split by group
    i, d = a; p = M.surface(d); k = (np.maximum(p, 0) // 64).astype(np.int64); m = (k < occ.shape).all(1); m[m] = occ[tuple(k[m].T)]; p = p[m]; r = np.random.default_rng(i).random(len(p)) < .5; p = p[r]; k = tuple(k[m][r].T); return [p[o[k]] for o in og]
def score(S, X, N, seed, step=1 << 20):                          # pairs.score, with the nearest-point search in pieces
    P, I, B = S; lo, hi = np.maximum(X.min(0) - 40, 0).astype(int) // 64, (X.max(0) + 40).astype(int) // 64; T = cKDTree(X); keep = []
    J = [B[k] for a in range(lo[0], hi[0]+1) for b in range(lo[1], hi[1]+1) for c in range(lo[2], hi[2]+1) if (k := a << 40 | b << 20 | c) in B]
    if not J: return []
    def piece(js):
        j = np.concatenate([np.arange(*x) for x in js]); p, sid = P[j], I[j]; dist, i = T.query(p, distance_upper_bound=40.); k = np.isfinite(dist); p, sid, i = p[k], sid[k], i[k]; e = p - X[i]; h = (e * N[i]).sum(1); w = np.linalg.norm(e - h[:, None] * N[i], axis=1); k = w < 4; keep.append((p[k], sid[k], h[k]))
    js, n = [], 0
    for x in J:
        js.append(x); n += x[1] - x[0]
        if n >= step: piece(js); js, n = [], 0
    if js: piece(js)
    p, sid, h = (np.concatenate(x) for x in zip(*keep)); o = np.argsort(sid, kind='stable'); p, sid, h = p[o], sid[o], h[o]; rng = np.random.default_rng(seed); out = []
    for u, s, c in zip(*np.unique(sid, return_index=True, return_counts=True)):
        hh = h[s:s+c]; on = np.nonzero(np.abs(hh) < 6)[0]
        if len(on) < 30: continue
        a, b = rng.choice(on, 400), rng.integers(0, c, 400); r = np.linalg.norm(p[s + a] - p[s + b], axis=1); m = (r > 30) & (r < 160); out.append((int(u), int((np.abs(hh[a] - hh[b])[m] > 12).sum()), int(m.sum()), int(c), int(len(on)), float((np.abs(hh) > 12).mean())))
    return out
F = [open(f'{tmp}/{g}.xyz', 'wb') for g in range(G)]; C = [[] for _ in part]; n = 0
for b in range(0, len(D), 200):                                  # 200 surfaces at a time, so that nothing piles up
    with ThreadPoolExecutor(3) as ex:
        for i, x in enumerate(ex.map(one, list(enumerate(D))[b:b + 200]), b):
            for g, p in enumerate(x):
                if len(p): F[g].write(p.astype('<f4').tobytes()); C[g].append((i, len(p))); n += len(p)
for f in F: f.close()
print(len(D), 'surfaces,', n, 'points', flush=True); Q = [None] * len(A)
for g, idx in enumerate(part):
    P = np.fromfile(f'{tmp}/{g}.xyz', '<f4').reshape(-1, 3); os.remove(f'{tmp}/{g}.xyz'); I = np.repeat(np.array([i for i, _ in C[g]], np.int32), [c for _, c in C[g]]); key = np.zeros(len(P), np.int64)
    for c, s in ((0, 40), (1, 20), (2, 0)): key |= (np.maximum(P[:, c], 0) // 64).astype(np.int64) << s
    o = np.argsort(key, kind='stable'); P = P[o]; I = I[o]; key = key[o]; del o; s = np.flatnonzero(np.r_[True, key[1:] != key[:-1]]) if len(key) else np.zeros(0, int); S = P, I, dict(zip(key[s].tolist(), zip(s.tolist(), np.r_[s[1:], len(key)].tolist()))); del key
    for i in idx: Q[i] = score(S, A[i][1], A[i][2], int(i))
    del S, P, I
e = np.array([[sum(q[1] for q in o), sum(q[2] for q in o)] for o in Q]); W = [q for o in Q for q in o]; R = M.summary(e, W, len(D), len(A)); np.savez(out, e=e, names=[a[0] for a in A], overlaps=np.array([(i, *q) for i, o in enumerate(Q) for q in o])); print(os.path.basename(out)[:-4], R); print('largest memory', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024, 'MB')
