# Faster patch growing, track crossings and surface tracks for villa's spiral pipeline

Before a spiral fit can unroll a scroll, villa finds surface tracks, works out where they cross, and can grow surface patches from them. This repository has faster versions of those three steps. They need no graphics card.

| villa's script | villa today | Here | Same output? |
|---|---:|---:|---|
| `grow_track_graph.py`, 48 random starts on PHerc. 0826 | 133 s, 0.40 GB | **23 s**, 0.21 GB | Same patches and outlines. No point moves more than 0.15 voxel |
| the same, 24 random starts on PHerc. 0211 (larger patches) | 131 s, 0.28 GB | **33 s**, 0.22 GB | Same patches and outlines |
| the same, 300 random starts on PHerc. 0800 | 102 s | **26 s** | Same patches and outlines |
| `build_track_crossings.py`, the team's tracks of PHerc. 0009B (38 million points) | 4.4 s, 1.32 GB, 0.76 GB of temporary files | **1.7 s**, 0.52 GB, none | Yes, byte for byte |
| `extract_surface_tracks.py` on the processor, 192 slices of PHerc. 0826, 4 cores | 295 s | **37 s** | **No.** About 86 % of the tracks are identical (76 to 90 % on other pieces) |

With `--qhull-triangulation` the grower's patches are the same byte for byte too; the gain is then 3.9x on PHerc. 0826 and 2.5x on PHerc. 0211. [RESULTS.md](RESULTS.md) says how everything was measured. `villa_patches/patch_grower.patch` is the grower as a patch for villa.

## Run them

You need Python 3.11 or newer, a C++ compiler and a copy of villa.

```sh
pip install -r requirements.txt
python build.py --villa PATH_TO_VILLA        # compiles, under a minute
python try/run.py --villa PATH_TO_VILLA      # ten seconds: compares the tools with villa's own output on a small piece of PHerc. 0826

python patch_grower/grow_track_graph.py --help
python crossings/make_crossings.py TRACKS.dbm.vctracks TRACKS.dbm.crossings.npz --villa PATH_TO_VILLA
python tracks/extract_tracks.py --help       # only if the team has no tracks for your scroll
```

The team publishes tracks for many scrolls at `dl.ash2txt.org/datasets/spiral_datasets`. If its tracks cover only some slices, as on PHerc. 0009B, add `--z FIRST END` to the crossings command to get exactly the same file as villa.

## Limits

- Tested only on Linux (x86-64, Python 3.11 to 3.14, gcc and clang), not on a Mac or Windows.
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
```

## Licences

The code is under the MIT License. It contains no code from villa's GPL part (`volume-cartographer`): every file was compared with it, and with the GPL skeleton packages. [LICENCES.md](LICENCES.md) lists where each part comes from. The patches are made from Vesuvius Challenge data and are shared under CC BY-NC 4.0, like that data.

## Credits

Scans, surface predictions, tracks and the original scripts: [Vesuvius Challenge](https://scrollprize.org) and villa's authors. Held-out sheets for the fit test: ATLAS-15k, and the traced sheets of December 28 by ROSSAAT. Written with Claude Code.
