"""The verdict, by the rule written before the run (Addition 6 of PATCH_RULE.md). usage: judge.py DRIVE HOLDOUT BAND_PATCHES LADDERS|- STEPS"""
import json, lzma, struct, sys
import numpy as np
from scipy.spatial import cKDTree
import patchset, score
DRIVE, HOLD, BAND, LAD, STEPS = sys.argv[1:6]; STEPS = int(STEPS); LUCK, MIN_STEPS, TOO_WRONG = 5.0, 1500, 80.0

def holdout(path):
    b = open(path, "rb").read(); a, out = 0, []
    while a < len(b):
        c, n, m = struct.unpack("<III", b[a:a + 12]); r = lzma.decompress(b[a + 12:a + 12 + c]); a += 12 + c; k = np.frombuffer(r[:4 * n], "<i4"); p = np.frombuffer(r[4 * n:], "u1").reshape(3, 3, m).astype(np.int64)
        u = p[0] | p[1] << 8 | p[2] << 16; out.append((np.cumsum((u >> 1) ^ -(u & 1), axis=1).T / 2.0, np.repeat(np.arange(n), k)))
    return out

def sheets(grids, P, pid):
    """for each point: does it land on another fitted surface than most of its sheet (or on none)?"""
    w, _ = score.land2(grids, P); bad = np.ones(len(P), bool)
    for a, b in zip(*(lambda e: (e[:-1], e[1:]))(np.r_[0, np.flatnonzero(np.diff(pid)) + 1, len(pid)])):
        x = w[a:b]; ok = np.isfinite(x)
        if not ok.any(): continue
        f = x % 1; k = np.floor(x)
        if (f > .75).any() and (f < .25).any(): k = np.where(f < .25, k - 1, k)          # the sheet crosses the start of a turn
        v, c = np.unique(k[ok], return_counts=True); bad[a:b] = k != v[c.argmax()]
    return bad, float(np.isfinite(w).mean())

def main():
    G = {}
    for a in ("patches", "none"):
        with np.load(f"{DRIVE}/surfaces_{a}.npz") as z: G[a] = {k: z[k] for k in z.files}
    H = dict(zip(("surfaces", "atlas"), holdout(HOLD))); R = dict(steps=STEPS); _, pp = patchset.load(BAND); near = cKDTree(np.concatenate([g[:, v].T for v, g in pp]))
    for n, (P, pid) in H.items():
        S = {a: sheets(g, P, pid) for a, g in G.items()}; c = np.array([P[pid == p].mean(0) for p in range(pid.max() + 1)]); m = P[:, :2].mean(0)
        ang = np.floor((np.arctan2(c[:, 1] - m[1], c[:, 0] - m[0]) + np.pi) / (2 * np.pi) * 12); b = np.unique(np.c_[np.floor(c[:, 2] / 250), ang], axis=0, return_inverse=True)[1].ravel()[pid]
        k = b.max() + 1; N = np.bincount(b, minlength=k); E = {a: np.bincount(b, s[0], minlength=k) for a, s in S.items()}; d = np.random.default_rng(1).integers(0, k, (4000, k)); q = 100 * (E["patches"] - E["none"])[d].sum(1) / N[d].sum(1)
        far = near.query(P, distance_upper_bound=40)[0] > 40
        R[n] = dict(sheets=int(pid.max() + 1), points=len(P), wrong_with=round(100 * S["patches"][0].mean(), 2), wrong_without=round(100 * S["none"][0].mean(), 2), difference=round(100 * (S["patches"][0].mean() - S["none"][0].mean()), 2), range=[round(float(x), 2) for x in np.percentile(q, (2.5, 97.5))],
                    landed_with=round(100 * S["patches"][1], 1), landed_without=round(100 * S["none"][1], 1), away_from_patches=dict(points=int(far.sum()), wrong_with=round(100 * S["patches"][0][far].mean(), 2), wrong_without=round(100 * S["none"][0][far].mean(), 2)))
    if LAD != "-":
        P, W, L = score.ladders(LAD); r = {}
        for a, g in G.items(): i, ok, _, _ = score.pairs(score.land(g, P)[0], W, L); r[a] = round(100 * float((~ok).mean()), 2)
        R["ladders_for_information_only"] = dict(pairs=len(i), wrong_with=r["patches"], wrong_without=r["none"])
    s, t = R["surfaces"], R["atlas"]
    if STEPS < MIN_STEPS or s["wrong_without"] > TOO_WRONG: v = "DOESN'T COUNT: the fit was too short to tell anything"
    elif s["difference"] <= -LUCK and s["range"][1] < 0 and t["difference"] < 0: v = "PASSED: the patches make the fit better"
    elif s["difference"] >= LUCK and s["range"][0] > 0: v = "AGAINST US: the patches make the fit worse"
    else: v = "NOT DECIDED: the gap could be luck"
    R["verdict"] = v; json.dump(R, open(f"{DRIVE}/result.json", "w"), indent=1)
    x = [f"1. {v}.", f"2. Held-out points on the wrong fitted surface: {s['wrong_with']:.1f} % with our patches, {s['wrong_without']:.1f} % without ({s['points']:,} points on {s['sheets']} sheets, {STEPS:,} steps each).",
         f"3. Difference {s['difference']:+.1f} points, 95 % range {s['range'][0]:+.1f} to {s['range'][1]:+.1f}. Under {LUCK:.0f} points can be luck, since it is one fit each.",
         f"4. Second check, {t['sheets']} ATLAS sheets: {t['wrong_with']:.1f} % with, {t['wrong_without']:.1f} % without.",
         f"5. Away from our patches (more than 40 voxels): {s['away_from_patches']['wrong_with']:.1f} % with, {s['away_from_patches']['wrong_without']:.1f} % without. One band of one scroll."]
    open(f"{DRIVE}/summary.txt", "w").write("\n".join(x) + "\n"); print("\n".join(x))
main()
