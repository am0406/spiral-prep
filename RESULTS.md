# How the numbers were measured

Everything ran on Linux with 4 processor cores, 15 GB of memory and no graphics card, on real scroll data. "villa" is [ScrollPrize/villa](https://github.com/ScrollPrize/villa) at commit 583a11a; the scripts named here did not change up to 521da2e (main on December 30, 2026). **Nothing here has been built or run on a Mac yet.**

## Surface tracks

`tracks/extract_tracks.py` makes surface tracks from a surface prediction on the processor, like villa's `extract_surface_tracks.py`, with its own skeleton code instead of Kimimaro. The files have the same format, but **the tracks are not identical to villa's.**

| PHerc. 0826, one thread | villa | here | |
|---|---:|---:|---|
| 8 horizontal slabs | 103.7 s | 5.2 s | 20x faster |
| 8 vertical slabs | 77.6 s | 9.3 s | 8.4x faster |
| every 16th slab of 1,920 slices, with reading the data | 640 s of processor time, 1.65 GB | 111 s, 0.19 GB | 5.8x faster |

**How different?** With the same input and settings, about 90 to 93 % of the tracks are the same point for point, and the totals differ by less than 0.6 %. From the same 1,000 starting tracks, villa's grower makes 218 patches with villa's tracks and 216 with these. The ratio of their areas is 1.004 (95 % range 0.994 to 1.013), and they lie 0.02 voxel apart (median). Compared with the tracks the team published, whose slabs lie at another depth, the area ratio from 519 shared starting tracks is 0.92 (0.81 to 1.04).

**Not tested:** a whole scroll, macOS, and villa's graphics-card path.

## Crossings

PHerc. 0009B, whole scroll, 38 million track points, 4 threads:

| | villa | here |
|---|---:|---:|
| Time | 9.1 to 9.6 s | 4.5 to 5.6 s |
| Memory | 1.32 GB | 0.52 GB |
| Temporary files | 0.76 GB | none |

The file is the same byte for byte, and the same as the one the team published for that scroll (sha256 5e0feaca...). On PHerc. 0826 (432 million points) it takes 2.7 GB of memory. villa's script would need about 13.8 GB there plus 8.6 GB of temporary files; that is calculated from its array sizes, not run. All six arrays are the same as in the published file of PHerc. 0826.

What changed: villa puts all points into one sorted table on disk. This program goes through the scroll in layers and keeps only the current layer in memory. The rule for what counts as a crossing is villa's own C++ file, which is compiled in.

## Patches

`patch_grower/` is villa's `grow_track_graph.py` with its slow parts in C++. The same change as a patch for villa is `villa_patches/patch_grower.patch`; it applies to 583a11a and to 521da2e. One worker, whole command, random seeds:

| | villa | here | |
|---|---:|---:|---|
| PHerc. 0826, 48 seeds | 133.2 s, 404 MB | 23.0 s, 213 MB | 5.8x faster |
| PHerc. 0211, 24 seeds, patches about 3 times larger | 130.9 s, 284 MB | 33.3 s, 218 MB | 3.9x faster |

Processor time gives the same factors. Other programs ran on the machine at the same time, so they can be off by 10 to 20 %.

**Same patches.** On 505 seeds of PHerc. 0826 every seed gets the same decision (292 patches, 213 not written, with the same reasons), and all 292 patches have the same shape and outline. 126 are the same byte for byte. In the others the points move by a median of 0 and by 0.146 voxel at most. The reason is points that lie on one circle: two triangulations are then correct, and the C++ code may pick the other one. With `--qhull-triangulation` all 292 patches are the same byte for byte; the gain is then 3.9x on PHerc. 0826 and 2.5x on PHerc. 0211.

**What is left.** Most of the remaining time goes into the SLIM solver of the `igl` package, which is unchanged. Everything else is about 16 times faster. Seeds that end without a patch took 2.77 s and take 0.15 s.

## Quality of the patches

**The measure.** `patch_sets/compare/pairs.py` takes two points of one patch, 30 to 160 voxels apart, that lie straight above one patch of ATLAS-15k. The first point lies on the ATLAS patch. The pair is wrong if the height of the second differs by more than 12 voxels (about 0.1 mm), which is what happens when a patch changes to the next sheet. The definition is the one that the [traced sheets of December 28](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets) give for their own check; the code is mine. ATLAS patches were also made by a program and have mistakes too, so the percentages compare sets and are not error rates.

**The control.** With half of each patch moved by 12 to 25 voxels on purpose, the measure finds 27.1 % wrong pairs.

**PHerc. 0800, the one-time test.** The rule was written and pushed before the ATLAS patches of this scroll were opened: all patches of at least 80,000 square voxels that existed at that moment (6,884 patches, 27 % of the sheet covered), at least 100 ATLAS patches reached by both sets, and the upper end of the 95 % range of the difference below 0. Passed: 2.8 against 5.2 % at 368 places, 95 % range of the difference −3.3 to −1.6 points.

| PHerc. 0800 | Wrong pairs | 95 % range | ATLAS patches reached |
|---|---:|---|---:|
| These patches | 1.82 % | 1.49 to 2.15 | 1124 |
| Traced sheets of December 28, all | 4.63 % | 4.22 to 5.03 | 1899 |
| The same, cleaned by their authors | 3.62 % | 3.01 to 4.25 | 784 |
| These patches, half of each moved on purpose | 25.71 % | 24.75 to 26.69 | 1366 |
| Patches from the new track engine (three bands only) | 1.76 % | 1.41 to 2.12 | 1026 |

**PHerc. 0826, used while building.** 3.7 against 5.3 % at 233 places, 95 % range of the difference −2.8 to −0.4 points.

| PHerc. 0826 | Wrong pairs | 95 % range | ATLAS patches reached |
|---|---:|---|---:|
| These patches | 3.16 % | 2.54 to 3.82 | 432 |
| Traced sheets of December 28, all | 4.75 % | 4.10 to 5.43 | 581 |
| The same, cleaned by their authors | 3.46 % | 2.50 to 4.51 | 223 |
| These patches, half of each moved on purpose | 27.08 % | 25.75 to 28.45 | 461 |

Against the much smaller set that the same authors cleaned, there is no clear difference on either scroll (3.1 against 4.9 % and 5.0 against 3.7 %).

**The track engine, same opening.** Patches from its own tracks, z 8064 to 13824 of PHerc. 0800, the same condition: passed, 2.4 against 5.0 % at 361 places, 95 % range of the difference −3.5 to −1.8 points.

**One thing went wrong during the test.** Scoring all the sheets of December 28 needed more memory than this machine has, and stopped without a number. It was scored again with `patch_sets/compare/pairs_lean.py`, which keeps the points on disk. On two parts that had already finished it gives the same values, all of them.

**Inside the set.** villa's own overlap check (`vc_object_links --link-surface-overlaps`) links 4,710 overlapping pairs of the PHerc. 0826 patches and rejects 156 pairs (3 %) because they conflict.



**By coverage step.** Written before the scores: steps of 10 points of coverage; only the patches made in that step; the same places for both sets; a scroll is grown further only if its newest step (joined with the one before until there are at least 100 shared places) has the upper end of the 95 % range below 0.

| PHerc. 0800, covered | New patches | Wrong pairs, all places | Shared places | Ours | December 28 | 95 % range of the difference |
|---|---:|---:|---:|---:|---:|---|
| 0 to 10 % | 2,088 | 1.83 % | 132 | 2.93 % | 4.48 % | −3.09 to +0.00 |
| 10 to 20 % | 2,879 | 2.10 % | 159 | 2.87 % | 5.40 % | −4.00 to −1.05 |
| 20 to 30 % | 3,023 | 1.63 % | 172 | 2.27 % | 5.39 % | −4.33 to −1.92 |
| 30 to 40 % | 3,915 | 2.27 % | 211 | 3.35 % | 5.52 % | −3.62 to −0.86 |
| 40 to 50 % | 5,610 | 2.02 % | 262 | 2.80 % | 5.71 % | −3.94 to −1.84 |
| 50 to 60 % | 11,046 | 2.40 % | 475 | 3.42 % | 5.66 % | −3.07 to −1.40 |

| PHerc. 0826, covered | New patches | Wrong pairs, all places | Shared places | Ours | December 28 | 95 % range of the difference |
|---|---:|---:|---:|---:|---:|---|
| 0 to 10 % | 1,025 | 2.09 % | 49 | 1.72 % | 6.33 % | −7.74 to −2.15 |
| 10 to 20 % | 1,131 | 2.57 % | 56 | 2.23 % | 5.86 % | −5.90 to −1.37 |
| 20 to 30 % | 1,169 | 4.47 % | 47 | 6.85 % | 4.63 % | −1.51 to +6.56 |
| 30 to 40 % | 1,653 | 2.75 % | 81 | 2.57 % | 4.56 % | −3.74 to −0.42 |
| 40 to 50 % | 2,149 | 3.68 % | 94 | 3.64 % | 4.76 % | −3.07 to +1.22 |

PHerc. 0826 was stopped at 50 %: over its last steps the lead was no longer certain (3.2 against 4.6 %, 95 % range of the difference −2.6 to +0.1). PHerc. 0800 kept its lead up to 60 %, where it ends: over its last step it is 3.4 against 5.6 % (−3.1 to −1.4). It wasn't grown further because each new point took more than an hour.

**What wrong pairs are.** In trial patches on PHerc. 0211 (against an area finished by hand) and PHerc. 0826 (against ATLAS), most wrong places were offsets of 6 to 15 voxels inside one sheet, of the patch or of the reference. Real changes to another sheet happened in about 0.3 to 2 % of those patches.
