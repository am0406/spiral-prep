#!/usr/bin/env python3
"""The whole path on a small piece of PHerc. 0826 (384 x 576 x 576 voxels), next to what villa's own scripts made from it.

  python build.py --villa PATH_TO_VILLA            (once)
  python try/run.py --villa PATH_TO_VILLA [--out NEW_FOLDER]          about 20 seconds

1. surface prediction -> tracks, with this repository; compared with the tracks of villa's extract_surface_tracks.py (CPU)
2. villa's tracks -> crossings, with this repository; compared with the file of villa's build_track_crossings.py
3. villa's tracks -> patches, with this repository, 60 seeds, first as usual and then with --qhull-triangulation; compared with
   the patches of villa's grow_track_graph.py
For 2 and 3 it says whether the match is exact, and if not, how large the largest difference is. It fails where the README promises
more: crossings exact; patches at most 0.15 voxel apart, and exact with --qhull-triangulation (on Linux x86-64, where villa/ was made).
villa/ holds villa's results (commit 583a11a, Linux, made by make_reference.py).
"""
import argparse, glob, hashlib, json, os, platform, subprocess, sys, tarfile, time
import cv2, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); top = os.path.dirname(here)
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('--villa', required=True); p.add_argument('--out', default=f'{here}/out'); a = p.parse_args(); O = os.path.abspath(a.out)
if os.path.exists(O): sys.exit(f'{O} exists already: give another folder with --out')
os.makedirs(O); os.environ['OMP_NUM_THREADS'] = '1'; bad = 0

def run(name, *cmd):
    t = time.time(); r = subprocess.run([sys.executable, *cmd], capture_output=True, text=True); open(f'{O}/{name}.log', 'w').write(r.stdout + r.stderr); return r, time.time() - t
def tracks(s):
    o = np.fromfile(f'{s}/offsets.i64', '<i8'); c = np.fromfile(f'{s}/coordinates.i32', '<i4').reshape(-1, 3); return [c[i:j].tobytes() for i, j in zip(o[:-1], o[1:])], c
def turned(b): return np.frombuffer(b, '<i4').reshape(-1, 3)[::-1].tobytes()
def grid(d): return np.stack([cv2.imread(f'{d}/{c}.tif', cv2.IMREAD_UNCHANGED) for c in 'zyx'], -1)
def verdict(ok, text):
    global bad; bad += not ok; print(('  ' if ok else '  FAILED: ') + text)

with tarfile.open(f'{here}/villa/tracks.tar.xz') as t: t.extractall(f'{O}/villa', filter='data')
V = f'{O}/villa/villa.dbm.vctracks'; E = json.load(open(f'{here}/villa/expected.json'))

r, s = run('tracks', f'{top}/tracks/extract_tracks.py', '--predictions', f'{here}/predictions.zarr', '--out', f'{O}/ours.dbm', '--z-min', '9984', '--z-max', '10368', '--published', '--write', 'store')
if r.returncode: sys.exit(r.stderr[-3000:])
x, cx = tracks(f'{O}/ours.dbm.vctracks'); y, cy = tracks(V); w = set(y) | set(map(turned, y)); same = sum(b in w for b in x); same_tracks = same / len(x)
print(f'1. tracks, {s:.1f} s: {len(x)} tracks and {len(cx)} points here, {len(y)} and {len(cy)} from villa; {100 * same / len(x):.1f} % of the tracks are the same point for point (NOT EXACT, and not meant to be)')

r, s = run('crossings', f'{top}/crossings/make_crossings.py', V, f'{O}/villa.dbm.crossings.npz', '--villa', a.villa)
if r.returncode: sys.exit(r.stderr[-3000:])
print(f'2. crossings, {s:.1f} s'); h = hashlib.sha256(open(f'{O}/villa.dbm.crossings.npz', 'rb').read()).hexdigest(); exact = h == E['crossings_sha256']; verdict(exact, 'EXACT: the same file, byte for byte' if exact else 'NOT EXACT: another file than villa\'s'); summary = [f'crossings {"exact" if exact else "not exact"}']

ref = np.load(f'{here}/villa/patches.npz')
for name, option in (('patches', []), ('patches with --qhull-triangulation', ['--qhull-triangulation'])):
    d = f'{O}/' + name.replace(' ', '_'); os.makedirs(d, exist_ok=True); r, s = run(name.replace(' ', '_'), f'{top}/patch_grower/grow_track_graph.py', V, f'{O}/villa.dbm.crossings.npz', d, '--workers', '1', *option, '--seeds', *map(str, E['seeds']))
    print(f'3. {name}, {s:.1f} s'); found = {json.load(open(f'{q}/meta.json'))['seed_track_row']: grid(q) for q in glob.glob(f'{d}/*.tifxyz') if os.path.exists(f'{q}/meta.json')}
    verdict(sorted(map(str, found)) == sorted(ref.files), f'the same {len(ref.files)} of {len(E["seeds"])} seeds gave a patch' if len(found) == len(ref.files) else f'{len(found)} seeds gave a patch here, {len(ref.files)} with villa'); common = [k for k in found if str(k) in ref.files]
    outline = [k for k in common if ref[str(k)].shape == found[k].shape and ((ref[str(k)] < 0) == (found[k] < 0)).all()]; verdict(len(outline) == len(common), f'{len(outline)} of {len(common)} patches have the same outline')
    D = [float(np.abs(ref[str(k)] - found[k]).max()) for k in outline]; big, same = max(D, default=0.), sum(x == 0 for x in D); exact = big == 0 and len(outline) == len(ref.files) == len(found)
    limit = 0. if option and sys.platform == 'linux' and platform.machine() == 'x86_64' else .15
    verdict(big <= limit, 'EXACT: every coordinate is the same' if exact else f'NOT EXACT: {same} of {len(ref.files)} patches have the same coordinates, the largest difference is {big:.3g} voxel')
    summary.append(f'{name} {"exact" if exact else f"not exact, largest difference {big:.3g} voxel"}')
print(('Passed: ' if not bad else f'{bad} checks FAILED: ') + '; '.join(summary) + f'; {100 * same_tracks:.1f} % of the tracks the same.'); sys.exit(bool(bad))
