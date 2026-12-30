#!/usr/bin/env python3
"""Cover a whole scroll with machine-grown patches.

Runs villa's grow_track_graph.py (or a drop-in replacement) on random seeds of its own pool, batch after batch, and
skips a seed when the patches grown so far already cover most of its track. Stops at a target coverage or a time limit.
Restarting continues where the last run stopped.

  make_patch_set.py TRACKS.vctracks CROSSINGS.npz OUTDIR --grower .../grow_track_graph.py --workers 4 --target 0.3
"""
import argparse, glob, json, os, re, subprocess, sys, time
import numpy as np, cv2
from scipy.spatial import cKDTree

def grid(d):
    x, y, z = (cv2.imread(f'{d}/{c}.tif', cv2.IMREAD_UNCHANGED) for c in 'xyz'); return np.stack([z, y, x], -1).astype(np.float32)

def nodes(d):
    """positions and unit normals of the valid nodes of a patch"""
    g = grid(d).astype(np.float64); v = g[..., 0] >= 0; f = np.where(v[..., None], g, np.nan); p = np.pad(f, ((1, 1), (1, 1), (0, 0)), constant_values=np.nan)
    def diff(a, b): u = a - b; w = a - f; t = f - b; return np.where(np.isfinite(u), u, np.where(np.isfinite(w), w, t))
    n = np.cross(diff(p[1:-1, 2:], p[1:-1, :-2]), diff(p[2:, 1:-1], p[:-2, 1:-1])); n /= np.linalg.norm(n, axis=-1, keepdims=True); ok = v & np.isfinite(n).all(-1)
    return g[ok].astype(np.float32), n[ok].astype(np.float32)

class Tracks:
    def __init__(s, path):
        m = json.load(open(f'{path}/metadata.json')); s.p = np.memmap(f'{path}/coordinates.i32', '<i4', 'r', shape=(m['point_count'], 3)); s.o = np.fromfile(f'{path}/offsets.i64', '<i8'); s.len = np.fromfile(f'{path}/arclengths.f64', '<f8')
    def sample(s, k, step=8):
        q = np.asarray(s.p[s.o[k]:s.o[k + 1]], np.float32); d = np.cumsum(np.r_[0, np.linalg.norm(np.diff(q, axis=0), axis=1)]); return q[np.searchsorted(d, np.arange(0, d[-1] + 1e-6, step))]

def covered(T, P, N, S):
    """share of every track sample set in S that lies on a grown patch (within 4 voxels, inside its outline)"""
    if T is None: return np.zeros(len(S))
    n = np.array([len(x) for x in S]); q = np.concatenate(S); d, i = T.query(q, distance_upper_bound=16., workers=1); f = np.isfinite(d); on = np.zeros(len(q)); e = q[f] - P[i[f]]; h = (e * N[i[f]]).sum(-1); lat = np.sqrt(np.maximum(0, (e * e).sum(-1) - h * h)); on[f] = (np.abs(h) <= 4) & (lat <= 14.5)
    return np.add.reduceat(on, np.r_[0, np.cumsum(n)[:-1]]) / n

def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('tracks'); a.add_argument('crossings'); a.add_argument('out'); a.add_argument('--grower', required=True); a.add_argument('--python', default=sys.executable); a.add_argument('--workers', type=int, default=4)
    a.add_argument('--target', type=float, default=.3, help='stop when this share of the surface tracks (by length) is covered'); a.add_argument('--hours', type=float, default=1e9); a.add_argument('--batch', type=int, default=600); a.add_argument('--skip-covered', type=float, default=.4, help='skip a seed when more than this share of its track is covered'); a.add_argument('--random-seed', type=int, default=0); a.add_argument('--workers-file', help='read the number of workers from this file before every batch'); a.add_argument('--min-area', type=float, default=80000, help='ignore patches smaller than this many square voxels (villa\'s random mode drops them too)'); a = a.parse_args()
    t0 = time.time(); os.makedirs(a.out, exist_ok=True); T = Tracks(a.tracks); L = T.len; k = int(np.ceil(.3 * len(L))); pool = np.flatnonzero(L >= np.partition(L, len(L) - k)[len(L) - k]); rng = np.random.default_rng(a.random_seed); order = rng.permutation(pool)
    # a fixed random sample to measure coverage: tracks are drawn in proportion to their length, so each one counts once
    probe = [T.sample(i) for i in np.random.default_rng(12345).choice(len(L), 4000, p=L / L.sum())]; probe = [x for x in probe if len(x)]
    P, N, have, log, state = [], [], set(), f'{a.out}/grow.log', f'{a.out}/state.json'; pos = json.load(open(state))['pos'] if os.path.exists(state) else 0; small = 0; empty = 0
    while True:
        for d in sorted(glob.glob(f'{a.out}/*.tifxyz')):
            if d in have or not os.path.exists(f'{d}/meta.json'): continue
            have.add(d)
            if json.load(open(f'{d}/meta.json'))['area_vx2'] < a.min_area: small += 1; continue
            p, n = nodes(d); P.append(p); N.append(n)
        PP = np.concatenate(P) if P else None; NN = np.concatenate(N) if N else None; tree = cKDTree(PP) if P else None; cov = float(covered(tree, PP, NN, probe).mean()); h = (time.time() - t0) / 3600
        print(f'{time.strftime("%H:%M:%S")} patches {len(have) - small} (and {small} too small), seeds looked at {pos} of {len(order)}, share of the sheet covered {cov:.3f}, {h:.2f} h', flush=True)
        if cov >= a.target or h >= a.hours or pos >= len(order): break
        S = []
        while len(S) < a.batch and pos < len(order):
            c = order[pos:pos + 4 * a.batch]; x = [T.sample(i) for i in c]; q = covered(tree, PP, NN, x)
            for i, u in zip(c, q):
                pos += 1
                if u <= a.skip_covered: S.append(int(i))
                if len(S) == a.batch: break
        with open(log, 'a') as f: r = subprocess.run([a.python, a.grower, a.tracks, a.crossings, a.out, '--workers', open(a.workers_file).read().strip() if a.workers_file else str(a.workers), '--seeds', *map(str, S)], stdout=f, stderr=subprocess.STDOUT)
        json.dump(dict(pos=pos), open(state, 'w')); n = len(glob.glob(f'{a.out}/*.tifxyz')); empty = empty + 1 if n == len(have) else 0
        if empty >= 2: sys.exit(f'two batches without a single patch, grower exit code {r.returncode}, see {log}')
if __name__ == '__main__': main()
