"""slicepic.py SCROLL VOLUME Z Y0 X0 SIZE OUT.png NAME=DIR[,DIR...] ...   one CT slice, once for each set of surfaces, with every surface that crosses it drawn on top"""
import sys, os, glob, json, numpy as np, cv2
sys.path.insert(0, '/tmp/claude-0/s/318045216923/scratchpad/bundle/patches'); import ct
from concurrent.futures import ThreadPoolExecutor
from PIL import Image, ImageDraw, ImageFont
sc, vol, z0, y0, x0, n, out = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:7]), sys.argv[7]; K = max(1, 1500 // n)
def cut(d):
    """where one tifxyz surface crosses the plane z = z0: line pieces in x, y"""
    x, y, z = (cv2.imread(f'{d}/{c}.tif', -1) for c in 'xyz')
    if x is None: return None
    m = f'{d}/mask.tif'; v = (z >= 0) & (x >= 0) & ((cv2.imread(m, -1) > 0) if os.path.exists(m) else True); w = v & (np.abs(z - z0) < 40) & (y > y0 - 60) & (y < y0 + n + 60) & (x > x0 - 60) & (x < x0 + n + 60)
    if w.sum() < 3: return None
    out = []
    for a, b, c in (((0, 0), (0, 1), (1, 0)), ((1, 1), (0, 1), (1, 0))):
        g = lambda o, t: t[o[0]:t.shape[0] - 1 + o[0], o[1]:t.shape[1] - 1 + o[1]]; ok = g(a, v) & g(b, v) & g(c, v); P = []
        for p, q in ((a, b), (b, c), (c, a)):
            s, t = g(p, z) - z0, g(q, z) - z0; h = (s * t < 0) & ok; f = np.where(h, s / np.where(h, s - t, 1), np.nan); P.append(np.stack([g(p, x) + f * (g(q, x) - g(p, x)), g(p, y) + f * (g(q, y) - g(p, y))], -1))
        P = np.stack(P, -2); k = np.isfinite(P[..., 0]); r = k.sum(-1) == 2; out += [t[u] for t, u in zip(P[r], k[r])]
    return np.array(out) if out else None
I = ct.Vol(f'{sc}/volumes/{vol}-9.362um-1.2m-113keV-masked.zarr', 0).box((z0, y0, x0), (z0 + 1, y0 + n, x0 + n))[0]; big = cv2.resize(I, None, fx=K, fy=K, interpolation=cv2.INTER_CUBIC); F = ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf', 34); pan = []
for a in sys.argv[8:]:
    name, dirs = a.split('='); D = [d for q in dirs.split(',') for d in glob.glob(q + '/*/') if os.path.exists(d + 'meta.json')]
    with ThreadPoolExecutor(4) as ex: L = [s for s in ex.map(cut, D) if s is not None]
    im = Image.fromarray(big).convert('RGB'); d = ImageDraw.Draw(im); C = [(37, 125, 224), (244, 114, 48), (0, 184, 148), (240, 200, 40), (220, 90, 170), (120, 220, 90)]; tot = 0
    for i, s in enumerate(L):
        for p in s: d.line([tuple(((p[0] - [x0, y0]) * K + K / 2)), tuple(((p[1] - [x0, y0]) * K + K / 2))], fill=C[i % 6], width=4)
        c = s.mean(1) - [x0, y0]; tot += np.linalg.norm(s[:, 0] - s[:, 1], axis=1)[((c > 0) & (c < n)).all(1)].sum()
    w = Image.new('RGB', (im.width, im.height + 60), 'white'); w.paste(im, (0, 60)); ImageDraw.Draw(w).text((6, 8), name.replace('_', ' '), fill=(25, 25, 25), font=F); pan.append(w); print(name, len(L), 'surfaces,', round(tot * 9.362e-3, 1), 'mm of line')
W = Image.new('RGB', (sum(p.width for p in pan) + 24 * (len(pan) - 1), pan[0].height), 'white'); x = 0
for p in pan: W.paste(p, (x, 0)); x += p.width + 24
W.save(out); print(W.size)
