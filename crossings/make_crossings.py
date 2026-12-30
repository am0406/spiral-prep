#!/usr/bin/env python3
"""Build villa's crossings file from a packed track store, in little memory.

  make_crossings.py STORE.dbm.vctracks OUT.dbm.crossings.npz --villa PATH_TO_VILLA [--threads 4] [--z LO HI]

Writes the same file as villa's build_track_crossings.py (checked byte for byte on PHerc. 0009B; all six arrays on PHerc. 0826).
--z is the slice range that villa writes into the file (its --z-min / --z-max). It only fills in that entry: all tracks of the store
must lie inside it, or the program stops. Leave it out for a file over all slices.
A store that was written without its DBM has no signature to pass on; the file then works for growing patches, but villa's fit will
ask for the DBM.  Needs a C++20 compiler and numpy. The program is compiled once, next to this script.
"""
import argparse, json, os, subprocess, sys, tempfile
import numpy as np
A = (('source_ids', '<u8'), ('offsets', '<i8'), ('partners', '<i4'), ('self_local', '<i4'), ('partner_local', '<i4'), ('positions', '<f8'), ('clearances', '<f8'))
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('store'); p.add_argument('out'); p.add_argument('--villa', required=True); p.add_argument('--threads', type=int, default=os.cpu_count()); p.add_argument('--z', type=int, nargs=2, default=[None, None]); p.add_argument('--cxx', default=os.environ.get('CXX', 'c++')); a = p.parse_args()
if a.z[0] is not None and os.path.getsize(f'{a.store}/coordinates.i32'):
    z = np.memmap(f'{a.store}/coordinates.i32', '<i4', 'r')[::3]; n = 1 << 24; r = [(int(z[i:i + n].min()), int(z[i:i + n].max())) for i in range(0, len(z), n)]; lo, hi = min(r)[0], max(x[1] for x in r)
    if lo < a.z[0] or hi >= a.z[1]: sys.exit(f'the tracks of this store lie on slices {lo} to {hi}, not all inside --z {a.z[0]} {a.z[1]} (the end does not count). villa would leave such tracks out; this program does not. Nothing written.')
here = os.path.dirname(os.path.abspath(__file__)); exe, src = f'{here}/crossings', f'{here}/crossings.cpp'
if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src): subprocess.run([a.cxx, '-O3', '-std=c++20', '-pthread', f'-I{a.villa}/vc_object_store/include', src, f'{a.villa}/vc_object_store/src/TrackCrossings.cpp', '-o', exe], check=True)
with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(a.out))) as t:
    subprocess.run([exe, a.store, t, str(a.threads)], check=True); m = json.load(open(f'{a.store}/metadata.json'))
    meta = dict(version=1, db_signature=m.get('source_db_signature', []), angle_degrees=30.0, tangent_radius_voxels=12.0, cluster_local_index_radius=4, z_range=a.z)
    if m.get('source_db_digest'): meta['db_digest'] = m['source_db_digest']
    def arr(n, d): f = f'{a.store}/source_ids.u64' if n == 'source_ids' else f'{t}/{n}'; return np.memmap(f, d, 'r') if os.path.getsize(f) else np.empty(0, d)
    with open(a.out + '.part', 'wb') as f: np.savez(f, metadata=np.asarray(json.dumps(meta, sort_keys=True)), **{n: arr(n, d) for n, d in A})
    os.replace(a.out + '.part', a.out)
print('wrote', a.out, os.path.getsize(a.out), 'bytes')
