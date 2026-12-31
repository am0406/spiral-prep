# How the output was checked

Speed and memory are in [BENCHMARKS.md](BENCHMARKS.md), with the full commands. This page is about the output.

Except for the Mac test below, everything ran on Linux with 4 processor cores, 15 GB of memory and no graphics card, on real scroll data. "villa" is [ScrollPrize/villa](https://github.com/ScrollPrize/villa) at commit 583a11a; the scripts named here did not change up to 521da2e (main on December 30, 2026). On Linux the code also builds with clang and libc++, the C++ library that Macs use, and gives the same results.

**On a Mac** (MacBook Air M4) only the example in `try/` was run, against villa's results from Linux. Only the output was checked there, not the speed. The crossings are exact, byte for byte, and 89.6 % of the tracks are the same. The patches are not exact: 39 of 39 have the same outline, and the largest difference is 0.00244 voxel. With `--qhull-triangulation`, which is exact on Linux, 37 of 39 are exact on the Mac, and the largest difference is 0.000977 voxel.

## Patch growing

`patch_grower/` is villa's `grow_track_graph.py` with its slow parts in C++. The same change as a patch for villa is `villa_patches/patch_grower.patch`; it applies to 583a11a and to 521da2e.

**Same patches.** On 505 seeds of PHerc. 0826 every seed gets the same decision (292 patches, 213 not written, with the same reasons), and all 292 patches have the same shape and outline. 126 are the same byte for byte. In the others the points move by a median of 0 and by 0.146 voxel at most. The reason is points that lie on one circle: two triangulations are then correct, and the C++ code may pick the other one. On PHerc. 0800 all 107 patches have the same outline and no point moves more than 0.02 voxel. With `--qhull-triangulation` all 292 patches are the same byte for byte (on Linux).

**What is unchanged.** The SLIM solver of the `igl` package, which now takes most of the time.

## Crossings

**Same file.** On PHerc. 0009B (scan 20260319104112; the team's tracks cover slices 4500 to 7277, 38 million points) the file is the same byte for byte as the one the team published (sha256 5e0feaca...), if you give those slices: `--z 4500 7277`. Without them only this entry differs. On PHerc. 0826 (432 million points) all arrays are the same as in the published file.

villa's current version also writes a checksum of the tracks database into the file. This program passes it on if the packed tracks contain it. That is so in the bundled example, where the file is byte for byte villa's. The team's packed tracks of PHerc. 0009B are older and don't contain it.

What changed: villa puts all points into one sorted table on disk. This program goes through the scroll in layers and keeps only the current layer in memory. The rule for what counts as a crossing is villa's own C++ file, which is compiled in.

## Surface tracks

`tracks/extract_tracks.py` makes surface tracks from a surface prediction on the processor, like villa's `extract_surface_tracks.py`, with its own skeleton code instead of Kimimaro. The files have the same format, but **the tracks are not identical to villa's.**

**How different?** With the same input and settings, this share of the tracks is the same point for point: 86.2 % of 246,728 tracks on slices 9984 to 10176 of PHerc. 0826, 81.5 % of 116,016 tracks on every 16th slab of 1,920 slices there, 90 and 76 % on 8 horizontal and 8 vertical slabs of PHerc. 1203, 89.6 % on the small piece in `try/`. On PHerc. 0826 the number of tracks differs by less than 0.5 %.

On a small test piece, villa's grower makes 218 patches with villa's tracks and 216 with these, from the same 1,000 starting tracks. The ratio of their areas is 1.004 (95 % range 0.994 to 1.013), and they lie 0.02 voxel apart (median). All of those patches are small (under 80,000 square voxels). Compared with the tracks the team published, whose slabs lie at another depth, the area ratio from 519 shared starting tracks is 0.92 (0.81 to 1.04).

**Not tested:** a whole scroll, and villa's graphics-card path.

## Patch sets (experimental)

| Scroll | Scan | Patches | Area, overlaps counted more than once | Share of the surface tracks covered |
|---|---|---:|---:|---:|
| PHerc. 0800 | 20250521135224 (8.640 um) | 28,775 | 4,492 cm² | 33 % |
| PHerc. 0826 | 20250821151701 (9.362 um) | 7,115 | 1,687 cm² | 33 % |

**Covered** is the share of the team's surface tracks, by length, that lies within 4 voxels of a patch, from 4,000 random tracks. 95 % range: 32.0 to 34.4 % on PHerc. 0800, 31.4 to 33.7 % on PHerc. 0826. Up to half a grid cell beyond a patch's edge counts as covered; without that it is 30.6 and 30.3 %. Earlier versions of this repository said 60 and 50 %, because the tracks were weighted by their length twice. Each unpacked `meta.json` says how much was covered when that patch was made (`covered_before`), with the right weighting.

**Quality.** In the one spiral fit tested they made the result worse ([fit_test/](fit_test/README.md)). An independent check by another AI (Codex) compared an earlier release of the PHerc. 0800 patches with the traced sheets of December 28 at the same 35,758 pairs of points above ATLAS-15k patches: 0.30 against 0.27 % wrong, 95 % range of the difference −0.05 to +0.12 points. Earlier versions of this repository claimed a lead over that set. That score compared different points of the two sets and could miss large jumps, so the claim is withdrawn.
