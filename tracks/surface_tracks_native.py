"""Native CPU backend of ``extract_surface_tracks.py``: ``vc_spiral.surface_tracks`` in threads.

``run`` writes the DBM that ``extract_surface_tracks.py`` writes with Kimimaro: the same keys in
the same order, the same value format and the same resume rule. The tracks come from the engine
in ``cpp/surface_tracks.cpp``, so they are close to Kimimaro's but not identical.

The volume is read in one pass per slab family (``h``, ``vy``, ``vx``) along the family's thin
axis, so that every chunk is decoded once per pass. Threads decode a layer of chunks into
bit-packed slabs, trace the slabs that are complete and decode the next layer meanwhile. At most
two layers of slabs are in memory: 2.4 GB for a scroll of 24000 x 8000 x 8000 voxels in chunks of
192 with vertical slabs of 4 voxels every 16.
"""
from __future__ import annotations

import dbm
import json
import os
import pickle
import struct
import threading
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from vc_spiral import surface_tracks

# The layers, rows and columns of a family's slabs, as axes of the volume.
AXES = {'h': (0, 1, 2), 'vy': (1, 0, 2), 'vx': (2, 0, 1)}


class _Chunks:
    """The chunks of the predictions as uint8 arrays that are nonzero where the prediction is > 0.

    Local zarr v2 arrays in the layout of the surface predictions (uint8, blosc) are decoded
    straight from their chunk files, any other array through ``open_array``.
    """

    def __init__(self, path, open_array):
        self.path = os.fspath(path)
        self.local = threading.local()
        self.array = None
        meta = self._direct_meta()
        if meta:
            self.shape, self.size = tuple(meta['shape']), tuple(meta['chunks'])
            self.separator = meta.get('dimension_separator') or '.'
            return
        self.array = open_array(path)
        self.shape, self.size = tuple(self.array.shape), tuple(self.array.chunks)
        if len(self.shape) != 3:
            raise ValueError(f'{path}: expected a 3-D array, not shape {self.shape}')

    def _direct_meta(self):
        try:
            with open(os.path.join(self.path, '.zarray')) as stream:
                meta = json.load(stream)
        except (OSError, ValueError):
            return None
        direct = (len(meta['shape']) == 3 and meta['dtype'] in ('|u1', '<u1') and meta['order'] == 'C'
                  and (meta['compressor'] or {}).get('id') == 'blosc' and not meta['filters']
                  and meta['fill_value'] in (0, None))
        return meta if direct else None

    def read(self, index):
        """The chunk at ``index`` cut to the volume, or None when it is not stored (all zeros)."""
        begin = [i * size for i, size in zip(index, self.size)]
        end = [min(b + size, n) for b, size, n in zip(begin, self.size, self.shape)]
        if self.array is not None:
            box = tuple(slice(b, e) for b, e in zip(begin, end))
            return (np.asarray(self.array[box]) > 0).view(np.uint8)
        name = os.path.join(self.path, self.separator.join(map(str, index)))
        try:
            with open(name, 'rb') as stream:
                raw = stream.read()
        except FileNotFoundError:
            return None
        from numcodecs import blosc
        if not hasattr(self.local, 'chunk'):
            self.local.chunk = np.empty(self.size, np.uint8)
        chunk = self.local.chunk
        try:
            size, _, stored = struct.unpack_from('<4xIII', raw)
            if (size, stored) != (chunk.size, len(raw)):
                raise ValueError(f'{len(raw)} bytes, but its header says {stored} for {size} voxels')
            blosc.decompress(raw, chunk)
        except (struct.error, ValueError, RuntimeError) as error:
            raise OSError(f'damaged chunk {name}: {error}') from error
        return chunk[tuple(slice(e - b) for b, e in zip(begin, end))]


def _cut_slabs(chunks, pool, family, slabs, rows, work, spent):
    """Yield ``(i, work(i, bits))`` for the slabs ``[(begin, end), ...]`` of a family, in order.

    ``bits`` is the slab [layer][row][byte], cut to ``rows``; ``work`` runs in the pool.
    """
    t, r, c = AXES[family]
    size = chunks.size
    shape = (rows[1] - rows[0], -(-chunks.shape[c] // 64) * 8)

    def read(layer, row, first, touched):
        # one row of chunks, so that no two threads write to the same byte
        started = time.thread_time()
        index = [0, 0, 0]
        index[t], index[r] = layer, row
        skip = max(rows[0] - row * size[r], 0)
        found = Counter()
        for column in range(-(-chunks.shape[c] // size[c])):
            index[c] = column
            chunk = chunks.read(index)
            found['chunks' if chunk is not None else 'absent'] += 1
            if chunk is not None:
                if r == 0:
                    chunk = chunk[skip:rows[1] - row * size[r]]
                surface_tracks.pack_chunk(chunk, family, first, touched,
                                          row * size[r] + skip - rows[0], column * size[c])
        found['read'] = time.thread_time() - started
        return found

    layers = {}                                 # chunk layer: the slabs that it touches
    for i, (begin, end) in enumerate(slabs):
        for layer in range(begin // size[t], (end - 1) // size[t] + 1):
            layers.setdefault(layer, []).append(i)
    bits = {}

    def start_reading(layer):
        for i in layers[layer]:
            if i not in bits:
                bits[i] = np.zeros((slabs[i][1] - slabs[i][0], *shape), np.uint8)
        first = [slabs[i][0] - layer * size[t] for i in layers[layer]]
        touched = [bits[i] for i in layers[layer]]
        return [pool.submit(read, layer, row, first, touched)
                for row in range(rows[0] // size[r], (rows[1] - 1) // size[r] + 1)]

    order = sorted(layers)
    reading = start_reading(order[0]) if order else []
    for n, layer in enumerate(order):
        for future in reading:
            spent.update(future.result())
        working = [(i, pool.submit(work, i, bits.pop(i))) for i in layers[layer]
                   if slabs[i][1] <= (layer + 1) * size[t]]
        reading = start_reading(order[n + 1]) if n + 1 < len(order) else []
        for i, future in working:
            yield i, future.result()


def _pickled(points, offsets):
    """The value of a slab in the DBM."""
    offsets = offsets.tolist()
    return pickle.dumps([points[a:b] for a, b in zip(offsets[:-1], offsets[1:])])


def _foreground_box(bits):
    """y0, x0, y1, x1 (inclusive) of the set bits of one slice, or None."""
    ys = np.flatnonzero(bits.any(axis=1))
    if not len(ys):
        return None
    xs = np.flatnonzero(np.unpackbits(np.bitwise_or.reduce(bits), bitorder='little'))
    return ys[0], xs[0], ys[-1], xs[-1]


def extract(predictions_path, done, spent, *, z_min, z_max, geometry, open_array, threads=None,
            encode=_pickled, say=print):
    """Yield ``(key, encode(points, offsets))`` for every slab whose key is not in ``done``, in the
    order of the Kimimaro backend. Track i of a slab is ``points[offsets[i]:offsets[i + 1]]``.
    The Counter ``spent`` collects CPU seconds by step and the numbers of chunks, tracks and points."""
    chunks = _Chunks(predictions_path, open_array)
    Z, Y, X = chunks.shape
    z0, z1 = min(z_min, Z), min(z_max, Z)
    ds = geometry['downsample_factor']
    started = time.time()
    threads = threads or os.cpu_count()
    pool = ThreadPoolExecutor(threads)

    def trace(family, offset, bits):
        clock = time.thread_time()
        points, offsets, label = surface_tracks.slab_tracks(
            bits, chunks.shape[AXES[family][2]], family, offset, ds,
            geometry['dust_threshold'], geometry['max_area_threshold'])
        traced = time.thread_time()
        value = encode(points, offsets)
        return value, dict(label=(traced - clock) * label, skeletons=(traced - clock) * (1 - label),
                           encode=time.thread_time() - traced, tracks=len(offsets) - 1,
                           points=len(points))

    def run_pass(family, slabs, rows, work, total):
        """``_cut_slabs`` with progress lines and the time spent."""
        begun = said = time.time()
        ready = 0
        for i, (value, cost) in _cut_slabs(chunks, pool, family, slabs, rows, work, spent):
            yield i, value
            if cost is None:
                continue
            spent.update(cost)
            ready += 1
            now = time.time()
            if ready == total or now - said > 15:
                said = now
                left = (now - begun) / max(ready, 1) * (total - ready)
                say(f'{family:2}  {ready}/{total} slabs, {spent["tracks"]} tracks, '
                    f'{now - started:.0f} s, this pass needs about {left:.0f} s more')

    try:
        say(f'{predictions_path}: {Z} x {Y} x {X}, z {z0}..{z1}, {threads} threads, '
            f'{len(done)} keys done before')
        # Horizontal ribbons. The slices find_yx_range samples are read in the same pass.
        jobs = [(z, min(z + geometry['z_chunk_depth_h'], z_max, Z), f'h:{z}')
                for z in range(z_min, z_max, geometry['z_chunk_stride_h'])]
        jobs = [job for job in jobs if job[1] > job[0] and job[2] not in done]
        total = len(jobs)
        jobs += [(z, z + 1, None) for z in range(z0, z1, max(1, (z1 - z0) // 20))]
        jobs.sort(key=lambda job: job[:2])
        boxes = [(Y, X, 0, 0)]

        def horizontal(i, bits):
            z, _, key = jobs[i]
            return (_foreground_box(bits[0]), None) if key is None else trace('h', (z, 0, 0), bits)

        for i, value in run_pass('h', [job[:2] for job in jobs], (0, Y), horizontal, total):
            if jobs[i][2] is not None:
                yield jobs[i][2], value
            elif value is not None:
                boxes.append(value)
        y_min, x_min, _, _ = np.min(boxes, axis=0).tolist()
        _, _, y_max, x_max = np.max(boxes, axis=0).tolist()
        say(f'yx range (full-res): [{y_min} {x_min}] .. [{y_max} {x_max}]')

        for family, lo, hi, limit in (('vy', y_min, y_max, Y), ('vx', x_min, x_max, X)):
            # The slabs start on the downsample grid, like the horizontal tracks.
            starts = [w for w in range(lo - lo % ds, hi, geometry['yx_stride_v'])
                      if f'{family}:{w}' not in done] if z1 > z0 else []
            slabs = [(w, min(w + geometry['yx_chunk_thickness_v'], limit)) for w in starts]

            def vertical(i, bits, family=family, starts=starts):
                w = starts[i]
                return trace(family, (z0, w, 0) if family == 'vy' else (z0, 0, w), bits)

            for i, value in run_pass(family, slabs, (z0, z1), vertical, len(slabs)):
                yield f'{family}:{starts[i]}', value
    finally:
        # after an error or Ctrl-C, drop the tasks not started yet; running ones finish first
        pool.shutdown(cancel_futures=True)


def summary(spent):
    return (f'{spent["tracks"]} tracks, {spent["points"]} points; {spent["chunks"]} chunks decoded, '
            f'{spent["absent"]} not stored (zeros); CPU seconds: '
            + ', '.join(f'{step} {spent[step]:.1f}'
                        for step in ('read', 'label', 'skeletons', 'encode', 'write')))


def run(predictions_path, tracks_dbm_path, say=print, **options):
    """Extract every slab that is not yet in the DBM, storing each key as it completes."""
    spent = Counter()
    with dbm.open(tracks_dbm_path, 'c') as tracks_db:
        done = {key.decode() for key in tracks_db.keys()}
        for key, value in extract(predictions_path, done, spent, say=say, **options):
            started = time.thread_time()
            tracks_db[key] = value
            spent['write'] += time.thread_time() - started
    say(summary(spent))
