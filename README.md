# Faster patch growing, track crossings and surface tracks for villa's spiral pipeline

Before a spiral fit can unroll a scroll, villa finds surface tracks, works out where they cross, and can grow surface patches from them. This repository has faster versions of those three steps. They need no graphics card.

**The patch grower is 4.25 times faster on the example in this repository, with the same outlines and no point more than 0.0025 voxel away.** Another AI (Codex) measured this separately: 60 starts on one processor core, median of three runs each, 17.40 s with villa and 4.10 s here. In my own runs of the same test it is 4.0 times.

![Bar chart of the times in BENCHMARKS.md, villa today and here, for patch growing, track crossings and surface tracks](images/times.png)

![The same small area of one slice of PHerc. 0826, twice, with the patches drawn on the scan as lines: from villa's grower on the left, from the grower here on the right. The lines are in the same places.](images/same_patches.png)

| villa's script | villa today | Here | Same output? |
|---|---:|---:|---|
| `grow_track_graph.py`, the example, 60 starts, one core (Codex) | 17.4 s | **4.1 s** | Same outlines. No point moves more than 0.0025 voxel |
| the same, my own runs | 14.7 s | **3.7 s** | The same as in Codex's test |
| 48 random starts on PHerc. 0826, one core | 119 s | **21.9 s** | Same patches and outlines. No point moves more than 0.15 voxel |
| 24 random starts on PHerc. 0211 (larger patches), one core | 100 s | **27.5 s** | Same patches and outlines |
| 300 random starts on PHerc. 0800, one core | 102 s | **27.0 s** | Same patches and outlines |
| `build_track_crossings.py`, the team's tracks of PHerc. 0009B (38 million points), 4 cores | 4.6 s, 1.25 GB | **1.9 s**, 0.49 GB | Yes, the team's file byte for byte |
| `extract_surface_tracks.py` on the processor, 192 slices of PHerc. 0826, 4 cores | 282 s, 4.21 GB | **37.5 s**, 0.50 GB | **No.** About 86 % of the tracks are identical (76 to 90 % on other pieces) |

With `--qhull-triangulation` the grower's patches are exact on Linux: every coordinate is the same. On a Mac they are not quite exact: 37 of 39 are, and the largest difference is 0.000977 voxel. With this option the example is 2.9 times faster (Codex) or 2.7 times (my own runs). [BENCHMARKS.md](BENCHMARKS.md) has the full command, the inputs, the limits and each run's time for every number (for Codex's test only the medians, as it reported them). [RESULTS.md](RESULTS.md) says how the output was checked. `villa_patches/patch_grower.patch` is the grower as a patch for villa.

## Run them

You need Python 3.11 or newer, a C++ compiler and a copy of villa.

```sh
pip install -r requirements.txt
python build.py --villa PATH_TO_VILLA        # compiles, under a minute
python try/run.py --villa PATH_TO_VILLA      # 20 seconds: is the output the same as villa's on a small piece of PHerc. 0826? If not exactly, by how much?

python patch_grower/grow_track_graph.py --help
python crossings/make_crossings.py TRACKS.dbm.vctracks TRACKS.dbm.crossings.npz --villa PATH_TO_VILLA
python tracks/extract_tracks.py --help       # only if the team has no tracks for your scroll
```

The team publishes tracks for many scrolls at `dl.ash2txt.org/datasets/spiral_datasets`. If its tracks cover only some slices, as on PHerc. 0009B, add `--z FIRST END` to the crossings command to get exactly the same file as villa.

## Limits

- Tested on Linux (x86-64, Python 3.11 to 3.14, gcc and clang), not on Windows. My own times are all from Linux.
- On a Mac (my MacBook Air M4) only the example in this repository was run, against villa's results from Linux. Only the output was checked there, not the speed. The crossings are exact, byte for byte. The patches are not exact: 39 of 39 have the same outline, and the largest difference is 0.00244 voxel. 89.6 % of the tracks are the same.
- The grower makes the same patches as villa's default grower, good and bad ones.
- The track engine has only run on parts of PHerc. 0800, 0826 and 1203, not on a whole scroll.
- villa's track extraction also has a version for newer NVIDIA cards. The engine was only compared with the processor version.

## Experimental: patch sets

Patches made with villa's default grower (the faster version here), from the tracks that the team published. **Don't rely on them:**

- **They made the one spiral fit I tested worse.** PHerc. 0826, slices 8500 to 9500: 46.3 % of the held-out points on the wrong fitted surface with the patches, 40.2 % without. Details: [fit_test/](fit_test/README.md).
- **They are no better than the [traced sheets of December 28](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets).** In an independent check by another AI, at the same pairs of points on PHerc. 0800, 0.30 % against 0.27 % are wrong, no clear difference.
- Nobody has checked them one by one.
- They include the highest third of each scroll, which the team keeps back to judge the 3D ink prize. Don't train an ink model for that prize on them.

| Scroll | Scan | Patches | Area, overlaps counted more than once | Share of the surface tracks covered |
|---|---|---:|---:|---:|
| PHerc. 0800 | 20250521135224 (8.640 um) | 28,775 | 4,492 cm² | 33 % |
| PHerc. 0826 | 20250821151701 (9.362 um) | 7,115 | 1,687 cm² | 33 % |

Patches under 80,000 square voxels are left out (0.060 cm² on PHerc. 0800, 0.070 cm² on PHerc. 0826), as in villa's random mode. The coordinates belong to these volumes, not to the new reconstructions that the team has released since December 23.

```sh
python patch_sets/patchset.py unpack patch_sets/PHerc0826/*.patches FOLDER      # villa's tifxyz folders, which vc_object_ingest reads
python patch_sets/make_patch_set.py TRACKS.dbm.vctracks TRACKS.dbm.crossings.npz OUT --grower patch_grower/grow_track_graph.py --target 0.3      # make your own; stops at 30 % covered
python patch_sets/test_patchset.py                                              # patches survive packing and unpacking
```

## Licences

The code is under the MIT License. It contains no code from villa's GPL part (`volume-cartographer`): every file was compared with it, and with the GPL skeleton packages. [LICENCES.md](LICENCES.md) lists where each part comes from. The patches are made from Vesuvius Challenge data and are shared under CC BY-NC 4.0, like that data.

## Credits

Scans, surface predictions, tracks and the original scripts: [Vesuvius Challenge](https://scrollprize.org) and villa's authors. Held-out sheets for the fit test: ATLAS-15k, and the traced sheets of December 28 by ROSSAAT. Written with Claude Code.
