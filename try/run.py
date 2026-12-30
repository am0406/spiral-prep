#!/usr/bin/env python3
"""The whole path on a small piece of PHerc. 0826 (384 x 576 x 576 voxels), next to what villa's own scripts made from it.

  python build.py --villa PATH_TO_VILLA            (once)
  python try/run.py --villa PATH_TO_VILLA [--out NEW_FOLDER]          about ten seconds

1. surface prediction -> tracks, with this repository; compared with the tracks of villa's extract_surface_tracks.py (CPU)
2. villa's tracks -> crossings, with this repository; compared with the file of villa's build_track_crossings.py
3. villa's tracks -> patches, with this repository, 60 seeds; compared with the patches of villa's grow_track_graph.py
villa/ holds villa's results (commit 583a11a, Linux, made by make_reference.sh).
"""
import argparse, glob, hashlib, json, os, subprocess, sys, tarfile, time
import cv2, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); top = os.path.dirname(here)
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('--villa', required=True); p.add_argument('--out', default=f'{here}/out'); a = p.parse_args(); O = os.path.abspath(a.out)
if os.path.exists(O): sys.exit(f'{O} exists already: give another folder with --out')
os.makedirs(f'{O}/patches'); os.environ['OMP_NUM_THREADS'] = '1'; bad = 0

def run(name, *cmd):
    t = time.time(); r = subprocess.run([sys.executable, *cmd], capture_output=True, text=True); open(f'{O}/{name}.log', 'w').write(r.stdout + r.stderr); return r, time.time() - t
def tracks(s):
    o = np.fromfile(f'{s}/offsets.i64', '<i8'); c = np.fromfile(f'{s}/coordinates.i32', '<i4').reshape(-1, 3); return [c[i:j].tobytes() for i, j in zip(o[:-1], o[1:])], c
def turned(b): return np.frombuffer(b, '<i4').reshape(-1, 3)[::-1].tobytes()
def grid(d): return np.stack([cv2.imread(f'{d}/{c}.tif', cv2.IMREAD_UNCHANGED) for c in 'zyx'], -1)
def verdict(ok, text):
    global bad; bad += not ok; print(('  same: ' if ok else '  DIFFERENT: ') + text)

with tarfile.open(f'{here}/villa/tracks.tar.xz') as t: t.extractall(f'{O}/villa', filter='data')
V = f'{O}/villa/villa.dbm.vctracks'; E = json.load(open(f'{here}/villa/expected.json'))

r, s = run('tracks', f'{top}/tracks/extract_tracks.py', '--predictions', f'{here}/predictions.zarr', '--out', f'{O}/ours.dbm', '--z-min', '9984', '--z-max', '10368', '--published', '--write', 'store')
if r.returncode: sys.exit(r.stderr[-3000:])
x, cx = tracks(f'{O}/ours.dbm.vctracks'); y, cy = tracks(V); w = set(y) | set(map(turned, y)); same = sum(b in w for b in x)
print(f'1. tracks, {s:.1f} s: {len(x)} tracks and {len(cx)} points here, {len(y)} and {len(cy)} from villa; {100 * same / len(x):.1f} % of the tracks are the same point for point (not expected to be 100 %)')

r, s = run('crossings', f'{top}/crossings/make_crossings.py', V, f'{O}/villa.dbm.crossings.npz', '--villa', a.villa)
if r.returncode: sys.exit(r.stderr[-3000:])
print(f'2. crossings, {s:.1f} s'); h = hashlib.sha256(open(f'{O}/villa.dbm.crossings.npz', 'rb').read()).hexdigest(); verdict(h == E['crossings_sha256'], 'the file, byte for byte')

r, s = run('patches', f'{top}/patch_grower/grow_track_graph.py', V, f'{O}/villa.dbm.crossings.npz', f'{O}/patches', '--workers', '2', '--qhull-triangulation', '--seeds', *map(str, E['seeds']))
print(f'3. patches, {s:.1f} s'); ref = np.load(f'{here}/villa/patches.npz'); found = {json.load(open(f'{d}/meta.json'))['seed_track_row']: grid(d) for d in glob.glob(f'{O}/patches/*.tifxyz') if os.path.exists(f'{d}/meta.json')}
verdict(sorted(map(str, found)) == sorted(ref.files), f'{len(found)} of {len(E["seeds"])} seeds gave a patch, the same ones'); big, eq = 0., 0
for k, g in found.items():
    if str(k) not in ref.files or ref[str(k)].shape != g.shape or ((ref[str(k)] < 0) != (g < 0)).any(): verdict(False, f'outline of the patch of seed {k}'); continue
    d = np.abs(ref[str(k)] - g).max(); big = max(big, float(d)); eq += d == 0
verdict(big < .2, f'{eq} of {len(found)} patches have exactly the same numbers, largest difference {big:.3g} voxel')
print('Everything as expected.' if not bad else f'{bad} checks failed.'); sys.exit(bool(bad))
