#!/usr/bin/env python3
"""Whole-scroll driver of the native surface-track engine.

Runs the slabs villa's extract_surface_tracks.py would run (horizontal, then vertical zx and zy) in
threads and writes villa's DBM, villa's packed store (<out>.vctracks), or both.

    python extract_tracks.py --predictions P.zarr/0 --out tracks/P.dbm --z-min 0 --z-max 24297 \\
        --published --threads 4 --write store

The DBM and the store hold what villa's script and its converter would write from the same tracks.
With --write store no DBM is made: finished slabs wait in <out>.vctracks.parts, in 1 to 2 bytes per
point instead of 12, until the store is put together.

A run that was stopped or killed continues where it was when it is started again with the same
options. A chunk that is not stored counts as zeros, as zarr defines it; a damaged one stops the run.
"""
from __future__ import annotations

import argparse
import dbm
import hashlib
import io
import json
import os
import pickle
import struct
import sys
import time
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

import surface_tracks_native as native

# villa's extract_surface_tracks.py as shipped, and the settings of the published tracks
DEFAULTS = dict(downsample_factor=4, z_chunk_depth_h=4, z_chunk_stride_h=16, yx_chunk_thickness_v=4,
                yx_stride_v=64, dust_threshold=400, max_area_threshold=640_000)
PUBLISHED = dict(DEFAULTS, downsample_factor=2, z_chunk_depth_h=2, z_chunk_stride_h=8, yx_stride_v=16)
OPTIONS = dict(downsample_factor='--downsample-factor', z_chunk_depth_h='--depth-h',
               z_chunk_stride_h='--stride-h', yx_chunk_thickness_v='--thickness-v',
               yx_stride_v='--stride-v', dust_threshold='--dust-threshold',
               max_area_threshold='--max-area-threshold')


def say(*text):
    print(time.strftime('%H:%M:%S'), *text, flush=True)


def open_predictions(path):
    import zarr
    if '://' in path:
        return zarr.open_array(path, mode='r', storage_options={'anon': False} if path.startswith('s3://') else {})
    return zarr.open_array(path, mode='r')


def replace(path, data):
    """Write a small file so that a kill leaves the old one or the new one."""
    temporary = Path(f'{path}.tmp')
    temporary.write_bytes(data)
    os.replace(temporary, path)


# ------------------------------------------------------------------------------------------------
# Finished slabs of a run without a DBM

STEPS = np.array([(z, y, x) for z in (-1, 0, 1) for y in (-1, 0, 1) for x in (-1, 0, 1)], np.int32)


def encode_part(points, offsets, ds):
    """A slab's tracks as the bytes of a .npz file: first points, and a step code per point."""
    lengths = np.diff(offsets)
    codes = np.full(len(points), 13, np.uint8)
    if len(points):
        steps = np.diff(points, axis=0) // ds
        steps[offsets[1:-1] - 1] = 0                # from the end of a track to the next one
        if np.abs(steps).max(initial=0) > 1:
            raise ValueError('a track jumps over a cell')
        codes[1:] = (steps @ np.array([9, 3, 1])) + 13
    stream = io.BytesIO()
    np.savez_compressed(stream, codes=codes, first=points[offsets[:-1]], lengths=lengths, ds=ds)
    return stream.getvalue()


def decode_part(path):
    try:
        with np.load(path) as part:
            codes, first, lengths, ds = (part[name] for name in ('codes', 'first', 'lengths', 'ds'))
    except (ValueError, OSError, KeyError, EOFError) as error:
        raise SystemExit(f'{path} is damaged ({error}); delete it and start the run again') from error
    except Exception as error:                      # zipfile.BadZipFile, zlib.error
        raise SystemExit(f'{path} is damaged ({error}); delete it and start the run again') from error
    points = np.cumsum(STEPS[codes], axis=0, dtype=np.int32) * np.int32(ds)
    starts = np.cumsum(lengths) - lengths
    points += np.repeat(first - points[starts], lengths, axis=0)
    return points, lengths


def part_path(folder, key):
    return folder / f'{key.replace(":", "_")}.npz'


# ------------------------------------------------------------------------------------------------
# villa's packed store

def track_columns(key, ordinal, points, lengths):
    """What the store keeps of one key, computed as villa's write_packed_track_store does."""
    starts = np.cumsum(lengths) - lengths
    z = points[:, 0]
    steps = np.empty(len(points), np.float64)
    steps[1:] = np.linalg.norm(np.subtract(points[1:], points[:-1], dtype=np.float64), axis=1)
    steps[starts] = 0.0
    arclengths = np.add.reduceat(steps, starts)
    chords = np.linalg.norm(points[starts + lengths - 1].astype(np.float64)
                            - points[starts].astype(np.float64), axis=1)
    tortuosities = np.full(len(lengths), np.inf)
    np.divide(arclengths, chords, out=tortuosities, where=chords > 0)
    return {
        'coordinates.i32': points.astype('<i4', copy=False),
        'source_ids.u64': (np.uint64(ordinal) << np.uint64(32)) | np.arange(len(lengths), dtype='<u8'),
        'family_codes.i8': np.full(len(lengths), 0 if key.startswith('h:') else 1, np.int8),
        'z_bounds.i32': np.column_stack((np.minimum.reduceat(z, starts),
                                         np.maximum.reduceat(z, starts))).astype('<i4', copy=False),
        'arclengths.f64': arclengths.astype('<f8', copy=False),
        'tortuosities.f64': tortuosities.astype('<f8', copy=False),
    }


def in_order(pool, function, items, ahead):
    """``function(item)`` for every item, in order, with at most ``ahead`` results waiting."""
    waiting = deque()
    for item in items:
        waiting.append(pool.submit(function, item))
        if len(waiting) >= ahead:
            yield waiting.popleft().result()
    while waiting:
        yield waiting.popleft().result()


def write_store(destination, keys, load, metadata, threads):
    """Write the packed store of ``keys``; ``load(key)`` gives a key's points and track lengths."""
    keys = sorted(keys, key=str.encode)
    temporary = Path(f'{destination}.tmp')
    temporary.mkdir(exist_ok=True)
    names = ('coordinates.i32', 'offsets.i64', 'source_ids.u64', 'family_codes.i8', 'z_bounds.i32',
             'arclengths.f64', 'tortuosities.f64')
    streams = {name: open(temporary / name, 'wb') for name in names}
    tracks = points = 0
    said = time.time()

    def columns(job):
        ordinal, key = job
        coordinates, lengths = load(key)
        return (lengths, track_columns(key, ordinal, coordinates, lengths)) if len(lengths) else None

    pool = ThreadPoolExecutor(threads)
    try:
        streams['offsets.i64'].write(struct.pack('<q', 0))
        for n, found in enumerate(in_order(pool, columns, enumerate(keys), 2 * threads), 1):
            if found is not None:
                lengths, arrays = found
                for name, array in arrays.items():
                    array.tofile(streams[name])
                (points + np.cumsum(lengths)).astype('<i8').tofile(streams['offsets.i64'])
                tracks += len(lengths)
                points += int(lengths.sum())
            if n == len(keys) or time.time() - said > 15:
                said = time.time()
                say(f'store  {n}/{len(keys)} keys, {tracks} tracks, {points} points')
    finally:
        pool.shutdown(cancel_futures=True)
        for stream in streams.values():
            stream.close()
    replace(temporary / 'header.bin',
            struct.pack('<8sIIQQ4Q', b'VCTRK01\0', 1, 64, tracks, points, 0, 0, 0, 0))
    replace(temporary / 'metadata.json', json.dumps(
        dict(metadata, version=1, track_count=tracks, point_count=points), indent=2, sort_keys=True).encode())
    for path in temporary.iterdir():
        with open(path, 'rb') as stream:
            os.fsync(stream.fileno())
    os.replace(temporary, destination)
    say(f'wrote {destination}: {tracks} tracks, {points} points')


def remove_files(folder):
    """Delete a folder of plain files, such as an outdated store."""
    for path in folder.iterdir():
        path.unlink()
    folder.rmdir()


def dbm_signature(path):
    """The DBM's files as villa's tracks.py records them in a store."""
    files = [Path(path + suffix) for suffix in ('', '.db', '.dat', '.dir', '.bak', '.pag')]
    signature, digest = [], {}
    for file in files:
        if file.is_file():
            with open(file, 'rb') as stream:
                digest[file.name] = 'sha256:' + hashlib.file_digest(stream, 'sha256').hexdigest()
            signature.append([file.name, file.stat().st_size, file.stat().st_mtime_ns])
    return dict(source_db_signature=sorted(signature), source_db_digest=digest)


# ------------------------------------------------------------------------------------------------
# The command

def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--predictions', required=True, metavar='PATH', help='surface predictions, a zarr array')
    parser.add_argument('--out', required=True, metavar='DBM',
                        help='tracks DBM; the store is this name with .vctracks added')
    parser.add_argument('--z-min', type=int, required=True)
    parser.add_argument('--z-max', type=int, required=True, help='exclusive')
    parser.add_argument('--threads', type=int, default=os.cpu_count(), help='default: %(default)s')
    parser.add_argument('--write', choices=('dbm', 'store', 'both'), default='dbm', help='default: %(default)s')
    parser.add_argument('--published', action='store_true',
                        help='slabs of the published tracks: ' + ', '.join(
                            f'{OPTIONS[k]} {v}' for k, v in PUBLISHED.items() if v != DEFAULTS[k]))
    for name, option in OPTIONS.items():
        parser.add_argument(option, type=int, dest=name, help=f'default: {DEFAULTS[name]}')
    args = parser.parse_args(argv)
    geometry = dict(PUBLISHED if args.published else DEFAULTS)
    geometry.update({name: getattr(args, name) for name in OPTIONS if getattr(args, name) is not None})
    ds = geometry['downsample_factor']
    if not 0 <= args.z_min < args.z_max:
        parser.error('--z-min must be non-negative and less than --z-max')
    if min(geometry.values()) < 1 or args.threads < 1:
        parser.error('the slab settings and --threads must be at least 1')
    if (ds > min(geometry['z_chunk_depth_h'], geometry['yx_chunk_thickness_v'])
            or geometry['z_chunk_stride_h'] % ds or geometry['yx_stride_v'] % ds):
        parser.error('--downsample-factor must be at most the slab thickness and divide the strides')
    return args, geometry


def check_settings(path, settings, resuming):
    """Refuse to continue a run with other settings, which would mix two kinds of slabs."""
    if resuming:
        if path.exists():
            before = json.loads(path.read_text())
            other = [name for name in settings if before.get(name) != settings[name]]
            if other:
                raise SystemExit('cannot continue with other settings: ' + '; '.join(
                    f'{name} was {before.get(name)}, now {settings[name]}' for name in other)
                    + f'. Use the same ones or another --out ({path} holds the settings).')
        return
    replace(path, json.dumps(settings, indent=2).encode())


def check_villa_dbm(path, geometry, resuming):
    """villa's own rules for resuming a DBM (check_downsample_factor, check_vertical_slab_grid)."""
    record = Path(path + '.downsample_factor')
    if not resuming:
        replace(record, f'{geometry["downsample_factor"]}\n'.encode())
        return
    if not record.exists() or int(record.read_text()) != geometry['downsample_factor']:
        raise SystemExit(f'{path} holds slabs, but {record} does not say that they have '
                         f'--downsample-factor {geometry["downsample_factor"]}')
    for family in ('vy:', 'vx:'):
        starts = sorted(int(key[3:]) for key in resuming if key.startswith(family))
        if starts and (starts[0] % geometry['downsample_factor']
                       or any((w - starts[0]) % geometry['yx_stride_v'] for w in starts)):
            raise SystemExit(f'{path} has {family[:2]} slabs off the grid of these settings')


def main(argv=None):
    args, geometry = parse_args(argv)
    out, store = args.out, Path(args.out + '.vctracks')
    if args.write == 'store' and store.exists():
        say(f'{store} exists already: nothing to do (delete it to compute it again)')
        return
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    settings = dict(geometry, predictions=os.path.abspath(args.predictions) if '://' not in args.predictions
                    else args.predictions, z_min=args.z_min, z_max=args.z_max)
    options = dict(z_min=args.z_min, z_max=args.z_max, geometry=geometry, open_array=open_predictions,
                   threads=args.threads, say=say)
    if args.write == 'store':
        parts = Path(f'{store}.parts')
        parts.mkdir(exist_ok=True)
        done = {path.stem.replace('_', ':') for path in parts.glob('*.npz')}
        check_settings(parts / 'settings.json', settings, done)
        spent, ds = Counter(), geometry['downsample_factor']
        keys = set(done)
        for key, data in native.extract(args.predictions, done, spent, **options,
                                        encode=lambda points, offsets: encode_part(points, offsets, ds)):
            started = time.thread_time()
            replace(part_path(parts, key), data)
            keys.add(key)
            spent['write'] += time.thread_time() - started
        say(native.summary(spent))
        write_store(store, keys, lambda key: decode_part(part_path(parts, key)),
                    dict(source_settings=settings), args.threads)
        remove_files(parts)
        return
    with dbm.open(out, 'c') as database:
        done = {key.decode() for key in database.keys()}
    check_villa_dbm(out, geometry, done)
    check_settings(Path(out + '.settings.json'), settings, done)
    native.run(args.predictions, out, **options)
    if args.write == 'both':
        source = dbm_signature(out)
        if store.exists():
            if json.loads((store / 'metadata.json').read_text()).get('source_db_digest') == source['source_db_digest']:
                say(f'{store} is up to date')
                return
            remove_files(store)
        with dbm.open(out, 'r') as database:
            keys = [key.decode() for key in database.keys()]

        def load(key):
            with dbm.open(out, 'r') as database:
                tracks = pickle.loads(database[key])
            lengths = np.array([len(track) for track in tracks], np.int64)
            return (np.concatenate(tracks) if tracks else np.empty((0, 3), np.int32)), lengths

        write_store(store, keys, load, source, args.threads)


if __name__ == '__main__':
    main()
