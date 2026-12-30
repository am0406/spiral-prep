# Surface patches for three Grand Prize scrolls, and a faster tool to make them

The spiral fit unrolls a scroll from small patches of papyrus surface. This repository has patch sets for PHerc. 0800, PHerc. 0826 and PHerc. 0211, and the tool that made them: villa's own patch grower with the slow parts rewritten, 4 to 6 times faster, with the same patches as before.

**Read this first**

- The patches come from **villa's default grower**. This version is faster, but the method and the settings are villa's.
- They were **scored against ATLAS-15k patches, which were also made by a program**. The scores compare one set with another. They are not error rates.
- They have **not been tested in a spiral fit** yet. That needs a graphics card, which I don't have.
- They cover whole scrolls, including the part the team keeps back to judge the 3D ink prize (the highest third of each Grand Prize scroll). **Don't use patches from there to train an ink model for that prize.**

| Scroll | Scan | Patches | Area | Tracked surface covered |
|---|---|---:|---:|---:|
| PHerc. 0800 | 20250521135224 (8.640 um) | 2,268 | 427 cm² | 13 % |
| PHerc. 0826 | 20250821151701 (9.362 um) | 7,127 | 1,691 cm² | 50 % |

Area counts overlaps more than once. The sets are still growing: each scroll is meant to reach 70 %.

## How good are they?

Each set is compared with ATLAS-15k patches, which were also made by a program. Two points of one patch that lie above the same ATLAS patch should have the same height. If the heights differ by more than 12 voxels (0.11 mm), the pair counts as wrong.

| PHerc. 0826 | Wrong pairs | 95 % range |
|---|---:|---|
| These patches | 3.2 % | 2.5 to 3.8 |
| [Traced sheets of December 28](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets), all | 4.8 % | 4.1 to 5.4 |
| The same, cleaned by their authors (far fewer) | 3.5 % | 2.5 to 4.5 |

At the places that both reach, these patches have fewer wrong pairs than all their sheets (3.7 against 5.3 %). Against their cleaned set there is no clear difference. This scroll was used while building. A one-time test on PHerc. 0800, by a rule written before its ATLAS patches are opened, has not run yet.

![One scan slice of PHerc. 0826 with the patches of three sets drawn on it](pictures/cross_section.png)

*The same slice of PHerc. 0826, 4.5 mm wide, with each set's patches drawn as coloured lines. A good line stays on one sheet and doesn't cross to the next.*

![A hand-finished area above, the same area from machine patches below](pictures/pherc0211_hand_and_machine.png)

*An area of PHerc. 0211 finished by hand (above), and the same area put together from patches of the same tool that were started there on purpose (below). They cover 96.5 % of it, at a median distance of 0.8 voxel.*

## The tools

| villa's script | villa today | Here | Same output? |
|---|---:|---:|---|
| `grow_track_graph.py`, 48 random starts on PHerc. 0826 | 133 s, 0.40 GB | **23 s**, 0.21 GB | Same patches and outlines. No point moves more than 0.15 voxel |
| the same, 24 random starts on PHerc. 0211 (larger patches) | 131 s, 0.28 GB | **33 s**, 0.22 GB | Same patches and outlines |
| `build_track_crossings.py`, all of PHerc. 0009B | 9.1 s, 1.32 GB, 0.76 GB of temporary files | **4.5 s**, 0.52 GB, none | Yes, byte for byte |

With `--qhull-triangulation` the patches are the same byte for byte too; the gain is then 3.9x and 2.5x. [RESULTS.md](RESULTS.md) says how everything was measured.

`villa_patches/patch_grower.patch` is the same change as a patch for villa.

## Use the patches

```sh
python patch_sets/patchset.py unpack patch_sets/PHerc0826/*.patches FOLDER
```

This writes villa's tifxyz folders. The spiral fit takes them through `vc_object_ingest`, one `--surface` for each folder. The packed files are small (about 8 kB per cm²) because coordinates are rounded to 1/16 voxel, 0.6 micrometres.

The coordinates belong to the scans in the table, not to the new scans of December 23. [vctomo-align](https://github.com/AndreasHad04/vctomo-align) moves tifxyz folders to the new ones.

## Make your own

```sh
pip install -r requirements.txt
python build.py --villa PATH_TO_VILLA        # compiles, under a minute
python try/run.py --villa PATH_TO_VILLA      # ten seconds: compares the tools with villa's own output on a small piece of PHerc. 0826

python crossings/make_crossings.py TRACKS.dbm.vctracks TRACKS.dbm.crossings.npz --villa PATH_TO_VILLA
python patch_sets/make_patch_set.py TRACKS.dbm.vctracks TRACKS.dbm.crossings.npz OUT --grower patch_grower/grow_track_graph.py --target 0.7
```

The last command starts from random tracks, skips places that are already covered, and stops when 70 % of the tracked surface is covered. It can be stopped and started again. The team publishes tracks for many scrolls at `dl.ash2txt.org/datasets/spiral_datasets`.

## Limits

- Tested only on Linux (x86-64, Python 3.13), not on a Mac or Windows.
- Nobody has looked at each patch. A few change to another sheet: about 0.3 to 2 % of the patches in my checks on PHerc. 0211 and PHerc. 0826.
- Patches smaller than about 0.07 cm² are left out, as in villa's random mode. Patches overlap, so the total area is larger than the surface it covers.
- "Covered" means the share of the team's surface tracks that lie on a patch. Papyrus that the surface prediction missed isn't counted.

## Licences

The code is under the MIT License. It contains no code from villa's GPL part (`volume-cartographer`); I compared every file with it and with the GPL skeleton packages, and [LICENCES.md](LICENCES.md) lists where each part comes from. The patches and pictures are made from Vesuvius Challenge data and are shared under CC BY-NC 4.0, like that data.

## Credits

Scans, surface predictions, tracks and the original scripts: [Vesuvius Challenge](https://scrollprize.org) and villa's authors. Comparison sets: ATLAS-15k, and [the traced sheets of December 28](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets) by ROSSAAT, whose definition of a sheet jump I use. Written with Claude Code.
