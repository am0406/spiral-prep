#!/usr/bin/env python3
"""How the files in villa/ were made, with villa's own code (commit 583a11a, CPU, Linux):

1. villa.dbm: extract_surface_tracks.py on predictions.zarr, z 9984 to 10368, one Kimimaro process, with the slab settings of the
   published tracks (downsample 2, horizontal slabs 2 deep every 8, vertical slabs 4 thick every 16).  405 s with 2 workers.
2. this script: make_reference.py PATH_TO_VILLA FOLDER_WITH_VILLA_DBM FOLDER_WITH_VC_SPIRAL
   (villa's converter, build_track_crossings.py and grow_track_graph.py).  torch and kornia are replaced by empty modules, because
   these steps do not use them; vc_spiral is villa's compiled module.
"""
import glob, hashlib, json, os, subprocess, sys, tarfile
from unittest.mock import MagicMock
for m in ('torch', 'torch.nn', 'torch.nn.functional', 'torch.utils', 'torch.utils.data', 'kornia', 'kornia.geometry', 'kornia.filters'): sys.modules[m] = MagicMock()
villa, folder, native = sys.argv[1:4]; sys.path[:0] = [native, f'{villa}/spiral-fitting']; sys.dont_write_bytecode = True
import cv2, numpy as np
import build_track_crossings, tracks as T
here = os.path.dirname(os.path.abspath(__file__)); db = f'{folder}/villa.dbm'; assert T._load_native_track_crossings() is not None
if not os.path.isdir(db + '.vctracks'): T.write_packed_track_store(db, T.track_store_path(db))
build_track_crossings.build_cache(db, force=True, workers=2, show_progress=False)
L = np.fromfile(db + '.vctracks/arclengths.f64', '<f8'); k = int(np.ceil(.3 * len(L))); seeds = sorted(int(i) for i in np.random.default_rng(1).permutation(np.flatnonzero(L >= np.partition(L, len(L) - k)[len(L) - k]))[:60])
out = f'{folder}/patches'; os.makedirs(out, exist_ok=True)
if not glob.glob(f'{out}/*.tifxyz'): subprocess.run([sys.executable, f'{villa}/spiral-fitting/grow_track_graph.py', db + '.vctracks', db + '.crossings.npz', out, '--workers', '2', '--seeds', *map(str, seeds)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
g = {str(json.load(open(f'{d}/meta.json'))['seed_track_row']): np.stack([cv2.imread(f'{d}/{c}.tif', cv2.IMREAD_UNCHANGED) for c in 'zyx'], -1) for d in glob.glob(f'{out}/*.tifxyz') if os.path.exists(f'{d}/meta.json')}
os.makedirs(f'{here}/villa', exist_ok=True); np.savez_compressed(f'{here}/villa/patches.npz', **g)
with tarfile.open(f'{here}/villa/tracks.tar.xz', 'w:xz', preset=9) as t:
    t.add(db + '.vctracks', 'villa.dbm.vctracks')
json.dump(dict(crossings_sha256=hashlib.sha256(open(db + '.crossings.npz', 'rb').read()).hexdigest(), seeds=seeds), open(f'{here}/villa/expected.json', 'w'))
print(len(g), 'patches from', len(seeds), 'seeds;', *(f'{f} {os.path.getsize(f"{here}/villa/{f}") / 1e6:.2f} MB' for f in os.listdir(f'{here}/villa')))
