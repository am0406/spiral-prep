# Where each part comes from

villa has two kinds of licence. Most of it is MIT. The folder `volume-cartographer` is GPL-3.0, and `foundation/pgs-recon` is AGPL-3.0.

| Part | Made from | Licence |
|---|---|---|
| `patch_grower/grow_track_graph.py` | villa's MIT file `spiral-fitting/grow_track_graph.py`, with a few changes | MIT |
| `patch_grower/cpp/` | written for this repository, as a C++ version of that file | MIT |
| `patch_grower/cpp/grow_track_graph/lsqr.hpp` | follows `scipy.sparse.linalg.lsqr` | BSD 3-Clause, notice in the file |
| `villa_patches/patch_grower.patch` | the same code as a patch for villa's `spiral-fitting` | MIT |
| `crossings/` | written for this repository; follows villa's MIT file `spiral-fitting/tracks.py`. Building it compiles `vc_object_store/src/TrackCrossings.cpp` (MIT) from your villa copy | MIT |
| `tracks/` | written for this repository; does the job of villa's `spiral-fitting/extract_surface_tracks.py` without Kimimaro | MIT |
| `patch_sets/*.py`, `try/*.py`, `benchmarks/*.py`, `build.py` | written for this repository | MIT |
| `patch_sets/PHerc*/`, `try/predictions.zarr`, `try/villa/` | Vesuvius Challenge data (scans, surface tracks) | CC BY-NC 4.0 |

The programs call these packages, which you install yourself: numpy, scipy, nanobind, threadpoolctl and tifffile (BSD), zarr and numcodecs (MIT), OpenCV and rustworkx (Apache 2.0), and libigl (MPL 2.0; its GPL part, `igl.copyleft`, isn't used). villa's own grower already uses libigl. Kimimaro (GPL) isn't used.

## How copied code was looked for

`licence_check/overlap.py` removes comments and white space, then looks for runs of 16 equal words and signs that a file here shares with other people's code. Every program file here was compared with

- 1,047 files of `volume-cartographer`: the longest shared run is 41,
- 28 files of `pgs-recon`: the longest is 17,
- 57 source files of Kimimaro and the packages it is built on (dijkstra3d, cc3d, edt, osteoid; mostly GPL and LGPL): the longest is 18.

These runs were read. They are ordinary lines, such as the length of a vector, a timer, or "all four corners of a cell are valid". The only long match anywhere is `grow_track_graph.py` with villa's own MIT file, because it is a changed copy of that file.

This finds copied text. It can't show where an idea came from.
