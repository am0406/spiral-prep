# How the numbers were measured

Everything ran on Linux with 4 processor cores, 15 GB of memory and no graphics card, on real scroll data. "villa" is [ScrollPrize/villa](https://github.com/ScrollPrize/villa) at commit 583a11a; the scripts named here did not change up to 521da2e (main on December 30, 2026). **Nothing here has been built or run on a Mac yet.**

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

**The measure.** `patch_sets/compare/pairs.py` takes two points of one patch, 30 to 160 voxels apart, that lie straight above one patch of ATLAS-15k. The first point lies on the ATLAS patch. The pair is wrong if the height of the second differs by more than 12 voxels (0.11 mm), which is what happens when a patch changes to the next sheet. The definition is the one that the [traced sheets of December 28](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets) give for their own check; the code is mine. ATLAS patches were also made by a program and have mistakes too, so the percentages compare sets and are not error rates.

**The control.** With half of each patch moved by 12 to 25 voxels on purpose, the measure finds 27.1 % wrong pairs.

Each set is compared with ATLAS-15k patches, which were also made by a program. Two points of one patch that lie above the same ATLAS patch should have the same height. If the heights differ by more than 12 voxels (0.11 mm), the pair counts as wrong.

| PHerc. 0826 | Wrong pairs | 95 % range |
|---|---:|---|
| These patches | 3.2 % | 2.5 to 3.8 |
| [Traced sheets of December 28](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets), all | 4.8 % | 4.1 to 5.4 |
| The same, cleaned by their authors (far fewer) | 3.5 % | 2.5 to 4.5 |

At the places that both reach, these patches have fewer wrong pairs than all their sheets (3.7 against 5.3 %). Against their cleaned set there is no clear difference. This scroll was used while building. A one-time test on PHerc. 0800, by a rule written before its ATLAS patches are opened, has not run yet.

**What wrong pairs are.** On PHerc. 0211 and 0826 I looked at where the wrong places lie. Most are offsets inside one sheet of 6 to 15 voxels, of the patch or of the reference. Real changes to another sheet happen in about 0.3 to 2 % of the patches.
