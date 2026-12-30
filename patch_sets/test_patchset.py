#!/usr/bin/env python3
"""Patches must survive packing and unpacking.   python patch_sets/test_patchset.py      a few seconds

1. every 13th patch of a released file: unpack, pack, unpack again -> the same patches, areas and notes; also with voxel_um=...
2. a patch as villa's grower writes it: pack with the voxel size, unpack, pack again -> the same file
3. patches of two scans in one folder are refused, because a file holds only one
"""
import glob, json, os, shutil, subprocess, sys, tempfile
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.dont_write_bytecode = True
import patchset as ps

def patches(path):
    """-> header without the lists, {start: (area, covered before, valid nodes, coordinates)}"""
    h, P = ps.load(path); one = {k: v for k, v in h.items() if k not in ('seed_track_row', 'area_cm2', 'covered_before')}
    return one, {s: (a, c, *p) for s, a, c, p in zip(h['seed_track_row'], h['area_cm2'], h.get('covered_before') or [None] * len(P), P)}
def same(a, b, n):
    """b holds n patches, all of them as in a"""
    (h, p), (g, q) = a, patches(b); assert h == g, (h, g); assert len(q) == n and q.keys() <= p.keys(), 'other patches'
    for s in q: assert p[s][:2] == q[s][:2] and all(np.array_equal(x, y) for x, y in zip(p[s][2:], q[s][2:])), f'patch {s} changed'
def folder(d): return {os.path.relpath(f, d): open(f, 'rb').read() for f in glob.glob(f'{d}/*/*')}
def command(*a): r = subprocess.run([sys.executable, f'{here}/patchset.py', *a], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-2000:]

with tempfile.TemporaryDirectory() as t:
    R = f'{here}/PHerc0826/part_01.patches'; released = patches(R); command('unpack', R, f'{t}/a'); D = sorted(glob.glob(f'{t}/a/*')); keep = D[::13]
    for d in set(D) - set(keep): shutil.rmtree(d)
    command('pack', f'{t}/a', f'{t}/a.patches'); same(released, f'{t}/a.patches', len(keep))
    command('pack', f'{t}/a', f'{t}/b.patches', f'voxel_um={released[0]["voxel_um"]}'); same(released, f'{t}/b.patches', len(keep))
    command('unpack', f'{t}/a.patches', f'{t}/c'); A, C = folder(f'{t}/a'), folder(f'{t}/c'); assert A == C and len(A) == 4 * len(keep), 'other files after the second unpacking'
    print(f'1. {len(keep)} released patches: unpacked, packed and unpacked again, all {len(A)} files are the same')

    d = f'{t}/v/seed7.tifxyz'; os.makedirs(d); g = np.stack([*np.meshgrid(np.arange(9) * 20.25, np.arange(12) * 19.5, indexing='ij'), np.full((9, 12), 500.0625)]).astype(np.float32); g[:, 3:5, 4:7] = -1
    for c, x in zip('xyz', g): ps._write(f'{d}/{c}.tif', x)
    json.dump(dict(area_vx2=81234.5, area_cm2=81234.5 * 9.6e-4 ** 2, scale=[.05, .05], seed_track_row=7), open(f'{d}/meta.json', 'w'))
    command('pack', f'{t}/v', f'{t}/v.patches', 'voxel_um=8.64', 'scroll=Test'); a, _, valid, xyz = patches(f'{t}/v.patches')[1][7]
    assert a == round(81234.5 * 8.64e-4 ** 2, 4) and np.array_equal(xyz, g) and np.array_equal(valid, g[0] >= 0), 'the patch changed when it was packed'
    command('unpack', f'{t}/v.patches', f'{t}/w'); command('pack', f'{t}/w', f'{t}/w.patches'); same(patches(f'{t}/v.patches'), f'{t}/w.patches', 1)
    print("2. a patch as villa's grower writes it: the same after packing, unpacking and packing again")

    os.rename(f'{t}/w/Test_seed7.tifxyz', f'{t}/a/Test_seed7.tifxyz')
    try: ps.pack(f'{t}/a', f'{t}/x.patches'); sys.exit('3. FAILED: two scans went into one file')
    except ValueError: print('3. two scans in one folder: refused')
print('Everything as expected.')
