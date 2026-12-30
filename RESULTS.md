# How the numbers were measured

Everything ran on Linux with 4 processor cores, 15 GB of memory and no graphics card, on real scroll data. "villa" is [ScrollPrize/villa](https://github.com/ScrollPrize/villa) at commit 583a11a; the scripts named here did not change up to 521da2e (main on December 30, 2026). **Nothing here has been built or run on a Mac yet.** It does build with clang and libc++, the C++ library that Macs use, and gives the same results there.

## Patch growing

`patch_grower/` is villa's `grow_track_graph.py` with its slow parts in C++. The same change as a patch for villa is `villa_patches/patch_grower.patch`; it applies to 583a11a and to 521da2e. One worker, whole command, random seeds:

| | villa | here | |
|---|---:|---:|---|
| PHerc. 0826, 48 seeds | 133.2 s, 404 MB | 23.0 s, 213 MB | 5.8x faster |
| PHerc. 0211, 24 seeds, patches about 3 times larger | 130.9 s, 284 MB | 33.3 s, 218 MB | 3.9x faster |
| PHerc. 0800, 300 seeds | 101.5 s | 26.4 s | 3.8x faster |

Processor time gives the same factors. Other programs ran on the machine during the first two rows, so those can be off by 10 to 20 %.

**Same patches.** On 505 seeds of PHerc. 0826 every seed gets the same decision (292 patches, 213 not written, with the same reasons), and all 292 patches have the same shape and outline. 126 are the same byte for byte. In the others the points move by a median of 0 and by 0.146 voxel at most. The reason is points that lie on one circle: two triangulations are then correct, and the C++ code may pick the other one. On PHerc. 0800 all 107 patches have the same outline and no point moves more than 0.02 voxel. With `--qhull-triangulation` all 292 patches are the same byte for byte; the gain is then 3.9x on PHerc. 0826 and 2.5x on PHerc. 0211.

**What is left.** Most of the remaining time goes into the SLIM solver of the `igl` package, which is unchanged. Everything else is about 16 times faster. Seeds that end without a patch took 2.77 s and take 0.15 s.

## Crossings

PHerc. 0009B (scan 20260319104112), the tracks the team published: slices 4500 to 7277, 38 million points. 4 threads:

| | villa | here |
|---|---:|---:|
| Time | 4.4 s | 1.7 s |
| Time while other programs ran | 9.1 to 9.6 s | 4.5 to 5.6 s |
| Memory | 1.32 GB | 0.52 GB |
| Temporary files | 0.76 GB | none |

The file is the same byte for byte, and the same as the one the team published for that scroll (sha256 5e0feaca...). For that, give the slices that the team wrote into it: `--z 4500 7277`. Without them only this entry differs. On PHerc. 0826 (432 million points) it takes 2.7 GB of memory. villa's script would need about 13.8 GB there plus 8.6 GB of temporary files; that is calculated from its array sizes, not run. All six arrays are the same as in the published file of PHerc. 0826.

What changed: villa puts all points into one sorted table on disk. This program goes through the scroll in layers and keeps only the current layer in memory. The rule for what counts as a crossing is villa's own C++ file, which is compiled in.

## Surface tracks

`tracks/extract_tracks.py` makes surface tracks from a surface prediction on the processor, like villa's `extract_surface_tracks.py`, with its own skeleton code instead of Kimimaro. The files have the same format, but **the tracks are not identical to villa's.**

| Whole command, with reading the scan | villa | here | |
|---|---:|---:|---|
| PHerc. 0826, slices 9984 to 10176, all 684 slabs, 4 cores | 295 s | 37 s | 8.0x faster |
| the same on 1 core | 700 s | 106 s | 6.6x faster |
| PHerc. 0826, every 16th slab of 1,920 slices, 1 core | 528 s, 1.65 GB | 118 to 136 s, 0.19 GB | 3.9 to 4.5x faster |
| PHerc. 1203, 8 horizontal slabs, 1 core | 103.7 s | 5.2 s | 20x faster |
| PHerc. 1203, 8 vertical slabs, 1 core | 77.6 s | 9.3 s | 8.4x faster |

The first two rows are the ones to expect in real use. The gain depends on how full the slabs are, and on how much of the reading neighbouring slabs can share. On 4 cores this program takes 0.50 GB; the largest of villa's worker processes takes 1.48 GB.

**How different?** With the same input and settings, this share of the tracks is the same point for point: 86.2 % on the 684 slabs (246,728 tracks), 81.5 % on every 16th slab (116,016 tracks), 90 and 76 % on the slabs of PHerc. 1203, 89.6 % on the small piece in `try/`. On PHerc. 0826 the number of tracks differs by less than 0.5 %.

On a small test piece, villa's grower makes 218 patches with villa's tracks and 216 with these, from the same 1,000 starting tracks. The ratio of their areas is 1.004 (95 % range 0.994 to 1.013), and they lie 0.02 voxel apart (median). All of those patches are small (under 80,000 square voxels). Compared with the tracks the team published, whose slabs lie at another depth, the area ratio from 519 shared starting tracks is 0.92 (0.81 to 1.04).

**Not tested:** a whole scroll, macOS, and villa's graphics-card path.

## Patch sets (experimental)

| Scroll | Scan | Patches | Area, overlaps counted more than once | Share of the surface tracks covered |
|---|---|---:|---:|---:|
| PHerc. 0800 | 20250521135224 (8.640 um) | 28,775 | 4,492 cm² | 33 % |
| PHerc. 0826 | 20250821151701 (9.362 um) | 7,115 | 1,687 cm² | 33 % |

**Covered** is the share of the team's surface tracks, by length, that lies within 4 voxels of a patch, from 4,000 random tracks. 95 % range: 32.0 to 34.4 % on PHerc. 0800, 31.4 to 33.7 % on PHerc. 0826. Up to half a grid cell beyond a patch's edge counts as covered; without that it is 30.6 and 30.3 %. Earlier versions of this repository said 60 and 50 %, because the tracks were weighted by their length twice. Each unpacked `meta.json` says how much was covered when that patch was made (`covered_before`), with the right weighting.

**Quality.** In the one spiral fit tested they made the result worse ([fit_test/](fit_test/README.md)). An independent check by another AI (Codex) compared an earlier release of the PHerc. 0800 patches with the traced sheets of December 28 at the same 35,758 pairs of points above ATLAS-15k patches: 0.30 against 0.27 % wrong, 95 % range of the difference −0.05 to +0.12 points. Earlier versions of this repository claimed a lead over that set. That score compared different points of the two sets and could miss large jumps, so the claim is withdrawn.
