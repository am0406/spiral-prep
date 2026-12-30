#!/usr/bin/env python3
"""Compile the three programs of this repository with one command.

  pip install -r requirements.txt
  python build.py --villa PATH_TO_VILLA          (c++ must be a C++20 compiler; another one: CXX=clang++ python build.py ...)
"""
import argparse, os, subprocess, sys, sysconfig, time
from concurrent.futures import ThreadPoolExecutor
import nanobind
here = os.path.dirname(os.path.abspath(__file__)); nb = nanobind.source_dir(); cxx = os.environ.get('CXX', 'c++')
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('--villa', required=True, help='a checkout of ScrollPrize/villa; one file of it is compiled into the crossings program'); villa = os.path.abspath(p.parse_args().villa)
ext = sysconfig.get_config_var('EXT_SUFFIX'); mac = ['-undefined', 'dynamic_lookup'] if sys.platform == 'darwin' else []
# -ffp-contract=off: no fused multiply-add, or the results would depend on the processor
flags = ['-O3', '-std=c++20', '-DNDEBUG', '-ffp-contract=off', '-fPIC', '-fvisibility=hidden', '-pthread']
inc = [f'-I{sysconfig.get_path("include")}', f'-I{nanobind.include_dir()}', f'-I{os.path.join(nb, "..", "ext", "robin_map", "include")}']

def module(folder, source, name):
    out = f'{here}/{folder}/vc_spiral'; os.makedirs(out, exist_ok=True); open(f'{out}/__init__.py', 'a').close()
    return [cxx, *flags, '-fno-strict-aliasing', *inc, '-shared', *mac, f'{here}/{folder}/{source}', f'{nb}/nb_combined.cpp', '-o', f'{out}/{name}{ext}']

jobs = {'tracks': module('tracks', 'surface_tracks.cpp', 'surface_tracks'),
        'patch grower': module('patch_grower', 'cpp/grow_track_graph.cpp', 'grow_track_graph'),
        'crossings': [cxx, *flags, f'-I{villa}/vc_object_store/include', f'{here}/crossings/crossings.cpp', f'{villa}/vc_object_store/src/TrackCrossings.cpp', '-o', f'{here}/crossings/crossings']}

def build(name):
    t = time.time(); r = subprocess.run(jobs[name], capture_output=True, text=True)
    print(f'{name}: ' + (f'built in {time.time() - t:.0f} s' if r.returncode == 0 else 'FAILED\n' + ' '.join(jobs[name]) + '\n' + r.stderr[-6000:]), flush=True); return r.returncode

with ThreadPoolExecutor(3) as pool: sys.exit(max(pool.map(build, jobs)))
