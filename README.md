# Faster patch growing, track crossings and surface tracks for villa's spiral pipeline

Before a spiral fit can unroll a scroll, villa finds surface tracks, works out where they cross, and can grow surface patches from them. This repository has faster versions of those three steps. They need no graphics card. It also has the patches made with the grower for PHerc. 0800 and PHerc. 0826, and the tests of those patches, including one that went against them.

## The tools

| villa's script | villa today | Here | Same output? |
|---|---:|---:|---|
| `grow_track_graph.py`, 48 random starts on PHerc. 0826 | 133 s, 0.40 GB | **23 s**, 0.21 GB | Same patches and outlines. No point moves more than 0.15 voxel |
| the same, 24 random starts on PHerc. 0211 (larger patches) | 131 s, 0.28 GB | **33 s**, 0.22 GB | Same patches and outlines |
| `build_track_crossings.py`, all of PHerc. 0009B | 9.1 s, 1.32 GB, 0.76 GB of temporary files | **4.5 s**, 0.52 GB, none | Yes, byte for byte |
| `extract_surface_tracks.py` on the processor, 16 slabs of PHerc. 0826 | 181 s | **14.5 s** | **No.** About 90 % of the tracks are identical. Patches grown from them passed a one-time test against ATLAS-15k; not tried in a spiral fit |

With `--qhull-triangulation` the patches are the same byte for byte too; the gain is then 3.9x and 2.5x. [RESULTS.md](RESULTS.md) says how everything was measured.

The patch sets below were made from the tracks that the team published, not from tracks of the new engine.

`villa_patches/patch_grower.patch` is the same change as a patch for villa.

## Run them

```sh
pip install -r requirements.txt
python build.py --villa PATH_TO_VILLA        # compiles, under a minute
python try/run.py --villa PATH_TO_VILLA      # ten seconds: compares the tools with villa's own output on a small piece of PHerc. 0826

python tracks/extract_tracks.py --help       # only if the team has no tracks for your scroll
python crossings/make_crossings.py TRACKS.dbm.vctracks TRACKS.dbm.crossings.npz --villa PATH_TO_VILLA
python patch_sets/make_patch_set.py TRACKS.dbm.vctracks TRACKS.dbm.crossings.npz OUT --grower patch_grower/grow_track_graph.py --target 0.7
```

The last command starts from random tracks, skips places that are already covered, and stops when 70 % of the tracked surface is covered. It can be stopped and started again. The team publishes tracks for many scrolls at `dl.ash2txt.org/datasets/spiral_datasets`.

## The patch sets

**Read this first**

- **In the one spiral fit tested, they made the result worse**: 46.3 % of the held-out points landed on the wrong fitted surface with the patches, 40.2 % without (PHerc. 0826, slices 8500 to 9500, rule written first). The reason isn't known yet. Test them on your own band before you rely on them. Details: [fit_test/](fit_test/README.md).
- The patches come from **villa's default grower**. This version is faster, but the method and the settings are villa's.
- They were **scored against ATLAS-15k patches, which were also made by a program**. The scores compare one set with another. They are not error rates.
- Each patch is marked **early** or **late**. Early patches were made while less than 30 % of the tracked surface was covered. If you want the safer ones, take only the `early_*` files. The difference is small: 1.9 % (early) against 2.3 % (late) wrong pairs on PHerc. 0800, 3.1 against 3.3 % on PHerc. 0826.
- They cover whole scrolls, including the part the team keeps back to judge the 3D ink prize (the highest third of each Grand Prize scroll). **Don't use patches from there to train an ink model for that prize.**

| Scroll | Scan | Patches | Early, late | Area | Tracked surface covered |
|---|---|---:|---:|---:|---:|
| PHerc. 0800 | 20250521135224 (8.640 um) | 28,775 | 7,990, 20,785 | 4,492 cm² | 60 % |
| PHerc. 0826 | 20250821151701 (9.362 um) | 7,115 | 3,313, 3,802 | 1,687 cm² | 50 % |

Area counts overlaps more than once. Early = made while less than 30 % was covered.

### How good are they?

Each set is compared with ATLAS-15k patches, which were also made by a program. Two points of one patch that lie above the same ATLAS patch should have the same height. If the heights differ by more than 12 voxels (about 0.1 mm), the pair counts as wrong.

![Share of wrong pairs for three sets on two scrolls](pictures/sheet_jumps.png)

**PHerc. 0800 was a one-time test.** The rule was written down before its ATLAS patches were opened: where both sets reach the same ATLAS patch, these patches must have a smaller share of wrong pairs than the [traced sheets of December 28](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets), with 95 % certainty. **They passed**: 2.8 against 5.2 % at 368 places, 95 % range of the difference −3.3 to −1.6 points. PHerc. 0826 was used while building (3.7 against 5.3 % at 233 places, 95 % range of the difference −2.8 to −0.4 points).

Against the much smaller set that the same authors cleaned, there is no clear difference on either scroll (3.1 against 4.9 % and 5.0 against 3.7 %). With half of each patch moved on purpose, the share rises to 26 %, so the measure does notice jumps. The PHerc. 0800 score belongs to the 6,884 patches that existed at the time of the test (27 % covered).

**Does quality drop as more is covered?** Both scrolls were scored again for every 10 points of coverage, against the December 28 sheets at the same places. The rule was written first: if the newest step no longer shows a clear lead, that scroll isn't grown further.

| Covered | PHerc. 0800: ours, theirs | PHerc. 0826: ours, theirs |
|---|---:|---:|
| 0 to 10 % | 2.9, 4.5 % | 1.7, 6.3 % |
| 10 to 20 % | 2.9, 5.4 % | 2.2, 5.9 % |
| 20 to 30 % | 2.3, 5.4 % | 6.8, 4.6 % |
| 30 to 40 % | 3.4, 5.5 % | 2.6, 4.6 % |
| 40 to 50 % | 2.8, 5.7 % | 3.6, 4.8 % |
| 50 to 60 % | 3.4, 5.7 % | not grown |

PHerc. 0826 was stopped at 50 %: over its last steps the lead was no longer certain (3.2 against 4.6 %, 95 % range of the difference −2.6 to +0.1). PHerc. 0800 kept its lead up to 60 %, where it ends: over its last step it is 3.4 against 5.6 % (−3.1 to −1.4). It wasn't grown further because each new point took more than an hour.

![One scan slice of PHerc. 0826 with the patches of three sets drawn on it](pictures/cross_section.png)

*The same slice of PHerc. 0826, 4.5 mm wide, with each set's patches drawn as coloured lines. A good line stays on one sheet and doesn't cross to the next.*

![A hand-finished area above, the same area from machine patches below](pictures/pherc0211_hand_and_machine.png)

*An area of PHerc. 0211 finished by hand (above), and the same area put together from patches of the same tool that were started there on purpose (below). They cover 96.5 % of it, at a median distance of 0.8 voxel.*

### Use the patches

```sh
python patch_sets/patchset.py unpack patch_sets/PHerc0826/early_*.patches FOLDER      # or *.patches for all of them
vc_object_ingest --db NEW.vcobj --author YOU --derive-uuids $(uuidgen) --volume-uuid 20250821151701 --scale-factor 1 --surface FOLDER
```

The first command writes villa's tifxyz folders; each `meta.json` says how much was already covered when the patch was made. The second is villa's own import tool; it puts all of them into an object store, which is what the spiral fit reads. It took all 28,775 patches of PHerc. 0800 and all 7,115 of PHerc. 0826 without a problem.

The packed files are small (about 8 kB per cm²) because coordinates are rounded to 1/16 voxel, 0.6 micrometres.

The coordinates belong to the scans in the table, not to the new scans of December 23. [vctomo-align](https://github.com/AndreasHad04/vctomo-align) moves tifxyz folders to the new ones.

## Limits

- Tested only on Linux (x86-64, Python 3.13), not on a Mac or Windows.
- villa's track extraction also has a version for newer NVIDIA cards. The engine here was only compared with villa's processor version, so its speed-up is no claim against a graphics card.
- The track engine has not been run on a whole scroll, only on parts of PHerc. 0826 and PHerc. 0800.
- Nobody has looked at each patch. A few change to another sheet: about 0.3 to 2 % of the trial patches checked on PHerc. 0211 and PHerc. 0826.
- Patches smaller than about 0.07 cm² are left out, as in villa's random mode. Patches overlap, so the total area is larger than the surface it covers.
- "Covered" means the share of the team's surface tracks that lie on a patch. Papyrus that the surface prediction missed isn't counted.

## Licences

The code is under the MIT License. It contains no code from villa's GPL part (`volume-cartographer`): every file was compared with it, and with the GPL skeleton packages. [LICENCES.md](LICENCES.md) lists where each part comes from. The patches and pictures are made from Vesuvius Challenge data and are shared under CC BY-NC 4.0, like that data.

## Credits

Scans, surface predictions, tracks and the original scripts: [Vesuvius Challenge](https://scrollprize.org) and villa's authors. Comparison sets: ATLAS-15k, and [the traced sheets of December 28](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets) by ROSSAAT, whose definition of a sheet jump is used here. Written with Claude Code.
