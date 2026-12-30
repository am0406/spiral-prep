#!/usr/bin/env python3
"""Small files for large sets of surface patches.

  patchset.py unpack SET.patches [SET2.patches ...] FOLDER      write villa's tifxyz folders (x.tif, y.tif, z.tif, meta.json)
                                                                every meta.json says how much was already covered when the patch was made
  patchset.py info   SET.patches [SET2.patches ...]             what is inside
  patchset.py pack   FOLDER OUT.patches [KEY=VALUE ...]         pack a folder of tifxyz patches; give voxel_um=... for the right area in cm2
                                                                (villa's tool always counts with 9.6 um). Unpacked patches can be packed
                                                                again: what their meta.json says is kept, so nothing has to be given

Coordinates are full-resolution voxels of the scan named in the header, rounded to 1/16 voxel (0.6 um).
Unpacking needs numpy and OpenCV (or tifffile); load() alone needs only numpy.
"""
import glob, json, lzma, os, struct, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
MAGIC, Q = b'PATCHSET2\n', 16
KEEP = ('scroll', 'volume', 'voxel_um', 'made_with')                                     # one value for the whole file; the rest is per patch

def _read(p):
    try: import cv2; return cv2.imread(p, cv2.IMREAD_UNCHANGED)
    except ImportError: import tifffile; return tifffile.imread(p)

def _write(p, a):
    try: import cv2; cv2.imwrite(p, a, [cv2.IMWRITE_TIFF_COMPRESSION, 5])                 # 5 = LZW, as villa writes them
    except ImportError: import tifffile; tifffile.imwrite(p, a)

def _encode(q, v):
    """q: rows x cols integers, v: valid nodes -> residuals whose double cumulative sum gives q back on the valid nodes"""
    R = np.zeros(q.shape, np.int64); up = np.zeros(q.shape[1], np.int64); at = np.arange(q.shape[1])
    for i in range(len(q)):
        k = np.maximum.accumulate(np.where(v[i], at, -1)); d = np.where(k >= 0, (q[i] - up)[np.maximum(k, 0)], 0)   # holes repeat the step of their left neighbour, so they cost nothing
        R[i] = np.diff(d, prepend=0); up = up + d
    return R

def pack(folder, out, names=None, **head):
    H, V, X, seeds, area, before = [], [], [], [], [], []; head = {k: float(v) if k == 'voxel_um' else v for k, v in head.items()}
    for d in names or sorted(glob.glob(f'{folder}/*.tifxyz')):
        if not os.path.exists(f'{d}/meta.json'): continue                                # still being written
        m = json.load(open(f'{d}/meta.json'))
        if m['seed_track_row'] in seeds: continue                                        # each start only once
        for k in KEEP + ('scale',):                                                      # what an unpacked patch says about itself
            if k in m and head.setdefault(k, m[k]) != m[k]: raise ValueError(f'{d}: {k} is {m[k]}, not {head[k]}')
        x, y, z = (_read(f'{d}/{c}.tif') for c in 'xyz'); v = (z >= 0) & (x >= 0); before.append(m.get('covered_before'))
        H.append(x.shape); V.append(np.packbits(v.ravel())); seeds.append(m['seed_track_row']); area.append(round(m['area_vx2'] * (head['voxel_um'] * 1e-4) ** 2 if 'voxel_um' in head and 'area_vx2' in m else m['area_cm2'], 4)); X += [_encode(np.round(c.astype(np.float64) * Q).astype(np.int64), v).ravel() for c in (x, y, z)]
    x = np.concatenate(X); u = ((x << 1) ^ (x >> 63)).astype(np.uint32); b = b''.join(((u >> s) & 255).astype(np.uint8).tobytes() for s in (0, 8, 16, 24)); head |= dict(quant=Q, seed_track_row=seeds, area_cm2=area) | (dict(covered_before=before) if set(before) - {None} else {})
    with open(out + '.part', 'wb') as f:
        f.write(MAGIC)
        for w in (json.dumps(head).encode(), np.array(H, '<i4').tobytes(), np.concatenate(V).tobytes(), b): c = lzma.compress(w, preset=6); f.write(struct.pack('<QQ', len(c), len(w))); f.write(c)
    os.replace(out + '.part', out); return len(H), sum(area)

def load(path):
    """-> header, list of (valid: rows x cols, xyz: 3 x rows x cols float32, -1 where there is no surface)"""
    with open(path, 'rb') as f:
        if f.read(len(MAGIC)) != MAGIC: raise ValueError(f'{path} is not a patch set')
        B = []
        for _ in range(4):
            c, n = struct.unpack('<QQ', f.read(16)); B.append(lzma.decompress(f.read(c)))
            if len(B[-1]) != n: raise ValueError(f'{path} is damaged')
    h = json.loads(B[0]); S = np.frombuffer(B[1], '<i4').reshape(-1, 2); V = np.frombuffer(B[2], np.uint8); p = np.frombuffer(B[3], np.uint8).reshape(4, -1).astype(np.uint32); u = p[0] | p[1] << 8 | p[2] << 16 | p[3] << 24; x = (u >> 1).astype(np.int64) ^ -(u & 1).astype(np.int64); out, a, b = [], 0, 0
    for r, c in S.tolist():
        k = (r * c + 7) // 8; v = np.unpackbits(V[a:a + k])[:r * c].reshape(r, c).astype(bool); a += k; g = np.cumsum(np.cumsum(x[b:b + 3 * r * c].reshape(3, r, c), 2), 1); b += 3 * r * c; g = (g / h['quant']).astype(np.float32); g[:, ~v] = -1; out.append((v, g))
    return h, out

def unpack(path, folder):
    h, P = load(path)
    def one(a):
        (v, g), seed, area, cov = a; n = f'{h.get("scroll", "patch")}_seed{seed}'; d = f'{folder}/{n}.tifxyz'; os.makedirs(d, exist_ok=True); w = g[:, v]
        for c, t in zip('xyz', g): _write(f'{d}/{c}.tif', t)
        json.dump(dict(type='seg', format='tifxyz', uuid=n, scale=h['scale'], bbox=[w.min(1).tolist(), w.max(1).tolist()], area_cm2=area, **(dict(area_vx2=round(area / (h['voxel_um'] * 1e-4) ** 2, 1)) if 'voxel_um' in h else {}), seed_track_row=seed, **({} if cov is None else dict(covered_before=cov)), **{k: h[k] for k in ('scroll', 'volume', 'voxel_um', 'made_with') if k in h}), open(f'{d}/meta.json', 'w'), indent=1)
    with ThreadPoolExecutor(8) as ex: list(ex.map(one, zip(P, h['seed_track_row'], h['area_cm2'], h.get('covered_before') or [None] * len(P))))
    return {(h.get('scroll'), s) for s in h['seed_track_row']}

if __name__ == '__main__':
    a = sys.argv[1:]
    if len(a) >= 3 and a[0] == 'pack': n, s = pack(a[1], a[2], **dict(k.split('=', 1) for k in a[3:])); print(f'{n} patches, {s:.1f} cm2 (overlaps counted more than once), {os.path.getsize(a[2]) / 1e6:.1f} MB')
    elif len(a) >= 3 and a[0] == 'unpack': print(len(set().union(*(unpack(p, a[-1]) for p in a[1:-1]))), 'patches written to', a[-1])
    elif len(a) >= 2 and a[0] == 'info':
        for p in a[1:]: h, P = load(p); print(p, {k: v for k, v in h.items() if not isinstance(v, list) or k == 'scale'}, len(P), 'patches', round(sum(h['area_cm2']), 1), 'cm2')
    else: sys.exit(__doc__)
