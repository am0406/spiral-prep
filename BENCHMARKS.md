# Benchmarks

Every speed and memory number in this repository, with the full command, the inputs, the limits and each run's time. Only for Codex's test the single times are missing: it reported the medians.

**What is timed:** the whole command by the clock, with starting Python, reading the input and writing the result. `benchmarks/job.py` does it. Lower is better.

**Same limits on both sides.** `taskset` gives both programs the same processor cores, and the thread settings are the same. villa and this repository take turns (villa, here, villa, here, ...), three runs each, every run into a new folder. One run before that isn't counted, and the input is in memory already. Nothing else was running.

**Compiled packages.** Python starts faster once its packages are compiled, as `pip` leaves them. All runs were made like that, except those of section 2: there every run, on both sides, took about 1 s longer than it would after a normal `pip install`.

**Machine:** a cloud machine with 4 cores (Intel Xeon, 2.10 GHz), 15 GB of memory, no graphics card, Ubuntu 24.04. Python 3.14.11, numpy 2.6.0, scipy 1.18.1, libigl 2.6.3, rustworkx 0.18.1, zarr 3.5.0, OpenCV 5.1.0, kimimaro 5.9.1, g++ 13.3. Both sides use the same Python and packages.

**villa:** commit 583a11a, unchanged except where it says so. The lines below build its compiled modules, `vc_reader` and `vc_spiral`. They need the system libraries listed in villa's `spiral-fitting/README.md`. Without `vc_spiral` villa's crossings step falls back to much slower Python code, so the last line checks that it loads.

```sh
V=PATH_TO_VILLA; T=https://dl.ash2txt.org/datasets/spiral_datasets
ONE="taskset -c 0 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1"
FOUR="taskset -c 0-3 env OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1"
pip install -r requirements.txt 'kimimaro[all]' connected-components-3d networkx tqdm pillow $V/vc_reader      # the extra packages are for villa's side
python build.py --villa $V
cmake -S $V/spiral-fitting/cpp -B vcs -DCMAKE_BUILD_TYPE=Release -DPython_EXECUTABLE=$(which python)
cmake --build vcs --target vc_spiral_track_crossings vc_spiral_track_store && cp vcs/vc_spiral/*.so $V/spiral-fitting/vc_spiral/
PYTHONPATH=$V/spiral-fitting python -c "import vc_spiral.track_crossings, vc_reader.geometry; print('villa is complete')"
```

## 1. Patch growing, bundled example, one core

**Measured separately by another AI (Codex)** at commit 2f65ff1, on its own machine: Python 3.12, 60 seeds, one processor core, the same thread limits, new output folders, three runs each.

| | Median of three runs, from its report | | Output |
|---|---:|---:|---|
| villa | **17.40 s** | | |
| here | **4.10 s** | **4.25x faster** | same outlines, largest difference 0.00244 voxel |
| here, `--qhull-triangulation` | **6.02 s** | 2.89x faster | every coordinate the same |

My own runs of the same test:

| | Run 1 | Run 2 | Run 3 | Median | |
|---|---:|---:|---:|---:|---:|
| villa | 15.32 s | 14.71 s | 14.73 s | **14.73 s** |  |
| here | 3.68 s | 3.67 s | 3.86 s | **3.68 s** | 4.0x faster |
| here, `--qhull-triangulation` | 5.37 s | 5.36 s | 5.99 s | **5.37 s** | 2.7x faster |

The output was the same as in Codex's test: 39 of 39 patches with the same outline, largest difference 0.00244 voxel, none with `--qhull-triangulation`.

```sh
python try/run.py --villa $V --out example            # makes the input: villa's tracks of a small piece of PHerc. 0826, and their crossings
mkdir -p out
IN="example/villa/villa.dbm.vctracks example/villa.dbm.crossings.npz"
SEEDS=$(python -c "import json; print(*json.load(open('try/villa/expected.json'))['seeds'])")
python benchmarks/job.py $ONE python $V/spiral-fitting/grow_track_graph.py $IN out/villa1 --workers 1 --seeds $SEEDS
python benchmarks/job.py $ONE python patch_grower/grow_track_graph.py      $IN out/here1  --workers 1 --seeds $SEEDS
python benchmarks/job.py $ONE python patch_grower/grow_track_graph.py      $IN out/qhull1 --workers 1 --seeds $SEEDS --qhull-triangulation
```

## 2. Patch growing, three scrolls, one core

The same two commands (villa and here) on the tracks that the team published. The seeds were drawn at random; the lists are in `benchmarks/`.

**PHerc. 0826**, scan 20250821151701, 48 seeds:

| | Run 1 | Run 2 | Run 3 | Median | |
|---|---:|---:|---:|---:|---:|
| villa | 116.88 s | 118.91 s | 129.43 s | **118.91 s** |  |
| here | 21.93 s | 21.23 s | 23.56 s | **21.93 s** | 5.4x faster |

**PHerc. 0211**, scan 20250821151803, 24 seeds, larger patches:

| | Run 1 | Run 2 | Run 3 | Median | |
|---|---:|---:|---:|---:|---:|
| villa | 104.14 s | 99.66 s | 99.94 s | **99.94 s** |  |
| here | 28.06 s | 27.29 s | 27.46 s | **27.46 s** | 3.6x faster |

**PHerc. 0800**, scan 20250521135224, 300 seeds:

| | Run 1 | Run 2 | Run 3 | Median | |
|---|---:|---:|---:|---:|---:|
| villa | 101.47 s | 109.89 s | 101.91 s | **101.91 s** |  |
| here | 26.72 s | 27.81 s | 27.00 s | **27.00 s** | 3.8x faster |

```sh
S=PHerc0826; D=20250821151701                         # or PHerc0211 20250821151803, or PHerc0800 20250521135224 (7, 9 and 16 GB)
N=${S}_${D}_surface_m7_L0_th0.2.dbm; mkdir $N.vctracks
for f in arclengths.f64 coordinates.i32 family_codes.i8 header.bin metadata.json offsets.i64 source_ids.u64 tortuosities.f64 z_bounds.i32; do curl -sR -o $N.vctracks/$f $T/$S/$D/tracks/$N.vctracks/$f; done
curl -sRO $T/$S/$D/tracks/$N.crossings.npz
mkdir -p out; IN="$N.vctracks $N.crossings.npz"; SEEDS=$(cat benchmarks/seeds_$S.txt)
python benchmarks/job.py $ONE python $V/spiral-fitting/grow_track_graph.py $IN out/villa1 --workers 1 --seeds $SEEDS
python benchmarks/job.py $ONE python patch_grower/grow_track_graph.py      $IN out/here1  --workers 1 --seeds $SEEDS
```

## 3. Crossings, four cores

The team's tracks of PHerc. 0009B, scan 20260319104112: slices 4500 to 7277, 38 million points.

| | Run 1 | Run 2 | Run 3 | Median | |
|---|---:|---:|---:|---:|---:|
| villa | 4.56 s | 4.62 s | 4.51 s | **4.56 s** |  |
| here | 1.90 s | 1.84 s | 1.93 s | **1.90 s** | 2.4x faster |

villa's time contains a checksum of the tracks database, which this program doesn't make (about 0.4 s). villa's script loads PyTorch without using it in this step; `benchmarks/without_torch.py` leaves that out, which makes villa's side faster.

```sh
U=$T/PHerc0009B/20260319104112/tracks; N=PHerc0009B_20260319104112_surface_m7_L2_th0.2.dbm; mkdir $N.vctracks; curl -sRO $U/$N
for f in arclengths.f64 coordinates.i32 family_codes.i8 header.bin metadata.json offsets.i64 source_ids.u64 tortuosities.f64 z_bounds.i32; do curl -sR -o $N.vctracks/$f $U/$N.vctracks/$f; done
python benchmarks/job.py $FOUR python benchmarks/without_torch.py $V/spiral-fitting/build_track_crossings.py $N --force --workers 4 --z-min 4500 --z-max 7277
python benchmarks/job.py $FOUR python crossings/make_crossings.py $N.vctracks here.npz --villa $V --threads 4 --z 4500 7277
```

## 4. Surface tracks, four cores

One full layer of the team's surface prediction of PHerc. 0826: slices 9984 to 10176, 684 slabs, with the slab settings of the team's published tracks. On villa's side four worker processes, here four threads.

| | Run 1 | Run 2 | Run 3 | Median | |
|---|---:|---:|---:|---:|---:|
| villa | 279.51 s | 284.06 s | 282.29 s | **282.29 s** |  |
| here | 34.59 s | 37.46 s | 37.86 s | **37.46 s** | 7.5x faster |

**The tracks are not identical:** 86.2 % of the 246,728 tracks here are the same point for point as one of villa's; the number of tracks differs by +0.17 %, the number of points by +0.08 %.

```sh
Z=PHerc0826/representations/predictions/surfaces/20250821151701-surface-20260413222639-surface-m7-L0-th0.2.zarr
aws s3 cp --no-sign-request --recursive --quiet s3://vesuvius-challenge-open-data/$Z/0 layer/0 --exclude '*' --include '.zarray' --include '52/*'      # 124 MB
# villa keeps its slab settings at the top of the file; these are the team's. The added import is needed for --slab-workers, which stops without it
sed 's/^import re$/import re\nimport sys/; s/^z_chunk_depth_h = 4/z_chunk_depth_h = 2/; s/^z_chunk_stride_h = 16/z_chunk_stride_h = 8/; s/^yx_stride_v = 64/yx_stride_v = 16/' $V/spiral-fitting/extract_surface_tracks.py > $V/spiral-fitting/extract_team.py
FOUR1="taskset -c 0-3 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1"
python benchmarks/job.py $FOUR1 python $V/spiral-fitting/extract_team.py --backend cpu --predictions layer/0 --out villa.dbm --z-min 9984 --z-max 10176 --downsample-factor 2 --slab-workers 4 --kimimaro-parallel 1 --no-packed-store
python benchmarks/job.py $FOUR1 python tracks/extract_tracks.py --predictions layer/0 --out here.dbm --z-min 9984 --z-max 10176 --published --threads 4
```

## Memory of the whole job

The most memory that all processes of the job held at one moment, from one more run of each command above with `python benchmarks/job.py --memory ...`. Shared memory is counted once, files mapped from disk are not counted.

| | villa | here |
|---|---:|---:|
| Crossings (section 3) | 1.25 GB | 0.49 GB |
| Surface tracks (section 4) | 4.21 GB | 0.50 GB |

## What is gone

Earlier versions of this repository had more numbers: tracks on one core and on single slabs, the memory of the grower, and the speed of parts of the grower. They were removed, because their settings weren't written down well enough.
