# Do the patches help the spiral fit? In this test, no: they made it worse

`spiral_patch_test.ipynb` runs two short spiral fits of slices 8500 to 9500 of PHerc. 0826 on a free Colab T4: one with the 980 patches of this repository that lie there, one without. Everything else is the same. It takes under 3 hours, saves to Google Drive every 5 minutes and goes on after a cut.

**Result, December 30** (free Colab T4, 12,000 steps for each fit, 124 minutes in all). By the rule below it counts against the patches.

| Held-out points on the wrong fitted surface | With patches | Without | Difference |
|---|---:|---:|---:|
| 786 traced sheets, 141,617 points (decides) | 46.3 % | 40.2 % | **+6.1 points**, 95 % range +3.4 to +8.1 |
| of these, more than 40 voxels from any of our patches | 51.6 % | 47.8 % | +3.8 |
| 32 ATLAS-15k sheets, 2,367 points | 31.9 % | 34.2 % | −2.3 |

- The fit without patches is as good as the published full fits of this band (38 to 40 %), so the fits were not too short to compare.
- The harm is larger close to the patches than away from them.
- The ATLAS sheets point the other way, but they are few. Repeated published fits differ by up to 4.6 points on them.
- The patches were given to villa as verified patches, which is how it reads patches from a store. Nobody had checked them by hand. Whether that, wrong patches, or something else is the reason has not been tested.
- One band of one scroll, one seed, one fit each. The held-out sheets were made by a program too.

- **Score:** 141,617 points on 786 held-out sheets ([traced sheets of December 28](https://huggingface.co/datasets/ROSSAAT/herculaneum-traced-sheets), CC BY-NC 4.0) and 2,367 points on 32 ATLAS-15k sheets. All points of one sheet should land on the same fitted surface. A spiral that hasn't been fitted gets 95 % wrong, the published full fits of this band 38 to 40 %.
- **Rule, written before the first run:** it counts against the patches if the fit with them has at least 5 points more wrong and the 95 % range stays above 0. It is passed if the fit with patches has at least 5 points fewer wrong, the 95 % range stays below 0, and the ATLAS sheets point the same way. Under 5 points can be luck, because it is one fit each.
- The winding ladders published for this band are only reported. An unfitted spiral does as well on them as a finished fit, so they mostly measure step size.

The settings and the starting script come from `kaggle/pcu-0826` in [Jashann/vesuvius-scrolling](https://github.com/Jashann/vesuvius-scrolling) (MIT). The fit is villa's `spiral-fitting` (MIT), commit 6bbe6e2. `source/` holds the programs that are packed into the notebook.
