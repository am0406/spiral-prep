"""Download only what the fit needs for slices Z0..Z1 of PHerc. 0826 and lay it out the way villa's fit_spiral.py expects.
usage: band_data.py VILLA_SPIRAL_FITTING DATASET_FOLDER      (safe to run again: finished parts are skipped)"""
import dbm.dumb, json, os, sys, threading, time, zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, requests
VILLA, D = sys.argv[1], Path(sys.argv[2]); sys.path.insert(0, VILLA)
Z0, Z1, T0 = 8500, 9500, time.time()
S3 = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com"
LAS = f"{S3}/PHerc0826/representations/predictions/lasagna/20250821151701-lasagna-20260419180421"
TR = "https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0826/20250821151701/tracks/PHerc0826_20250821151701_surface_m7_L0_th0.2.dbm.vctracks"
UMB = f"{S3}/PHerc0826/representations/umbilicus/20250821151701-umbilicus-20260808113303.json"
local = threading.local()

def get(url, a=None, b=None, missing_ok=False):
    """bytes of url (or bytes a..b of it); None if the file does not exist and that is allowed"""
    if not hasattr(local, "s"): local.s = requests.Session()
    for k in range(7):
        try:
            r = local.s.get(url, headers={"Range": f"bytes={a}-{b - 1}"} if a is not None else {}, timeout=120)
            if missing_ok and r.status_code in (403, 404): return None
            r.raise_for_status()
            if a is not None and len(r.content) != b - a: raise IOError(f"got {len(r.content)} of {b - a} bytes")
            return r.content
        except Exception as e:
            if k == 6: raise
            time.sleep(1.5 ** k)

def say(*a): print(f"[{time.time() - T0:5.0f} s]", *a, flush=True)

def tracks():
    import tracks as villa_tracks
    out = D / "tracks"; dbmf = out / "band.dbm"; store = Path(str(dbmf) + ".vctracks")
    if (store / "metadata.json").exists(): return say("tracks: already here")
    store.mkdir(parents=True, exist_ok=True)
    zb = np.frombuffer(get(f"{TR}/z_bounds.i32"), "<i4").reshape(-1, 2); off = np.frombuffer(get(f"{TR}/offsets.i64"), "<i8")
    k = np.flatnonzero((zb[:, 0] >= Z0) & (zb[:, 1] < Z1)); s, e = off[k] * 12, off[k + 1] * 12; n = np.diff(off)[k]; new = np.r_[0, np.cumsum(n)]
    for f, t in (("source_ids.u64", "<u8"), ("family_codes.i8", "i1"), ("arclengths.f64", "<f8"), ("tortuosities.f64", "<f8")):
        a = np.frombuffer(get(f"{TR}/{f}"), t); assert len(a) == len(zb); a[k].tofile(store / f)
    zb[k].tofile(store / "z_bounds.i32"); new.astype("<i8").tofile(store / "offsets.i64")
    cut = np.r_[True, (s[1:] - e[:-1] > 1 << 17)]; a = 0
    for i in range(1, len(k)):                                                            # and no request over 24 MB
        if cut[i]: a = i
        elif e[i] - s[a] > 24 << 20: cut[i] = True; a = i
    b = np.flatnonzero(cut); lim = np.r_[b[1:], len(k)]; XYZ = np.empty((new[-1], 3), "<i4")
    def job(q):
        i, j = q; raw = np.frombuffer(get(f"{TR}/coordinates.i32", int(s[i]), int(e[j - 1])), "<i4").reshape(-1, 3); o = s[i] // 12
        for t in range(i, j): XYZ[new[t]:new[t + 1]] = raw[s[t] // 12 - o:e[t] // 12 - o]
        return len(raw) * 12
    with ThreadPoolExecutor(12) as ex: got = sum(ex.map(job, zip(b.tolist(), lim.tolist())))
    z = XYZ[:, 0]; assert (np.minimum.reduceat(z, new[:-1]) == zb[k, 0]).all() and (np.maximum.reduceat(z, new[:-1]) == zb[k, 1]).all(), "tracks arrived damaged"
    XYZ.tofile(store / "coordinates.i32"); head = bytearray(get(f"{TR}/header.bin")); head[16:32] = np.array([len(k), new[-1]], "<u8").tobytes(); (store / "header.bin").write_bytes(head)
    # villa accepts the packed tracks only next to the database they were made from; a tiny stand-in takes its place
    db = dbm.dumb.open(str(dbmf), "n"); db[b"stand-in"] = b""; db.close()
    json.dump(dict(version=1, source_db_signature=[list(x) for x in villa_tracks._tracks_db_signature(str(dbmf))], track_count=len(k), point_count=int(new[-1])), open(store / "metadata.json", "w"))
    say(f"tracks: {len(k):,} of {len(zb):,} lie in the band, {new[-1]:,} points, {got / 1e9:.1f} GB read")

def lasagna(ch):
    dst = D / f"lasagna_inputs/PHerc0826_{ch}.ome.zarr"; done = dst / ".complete"
    if done.exists(): return say(f"{ch}: already here")
    src = f"{LAS}/PHerc0826_{ch}.ome.zarr"; (dst / "2").mkdir(parents=True, exist_ok=True)
    for f in (".zattrs", ".zgroup", "2/.zarray"):
        r = get(f"{src}/{f}", missing_ok=f != "2/.zarray")
        if r is not None: (dst / f).write_bytes(r)
    m = json.loads((dst / "2/.zarray").read_text()); c, sep = m["chunks"][0], m.get("dimension_separator", "."); ny, nx = (-(-m["shape"][i] // m["chunks"][i]) for i in (1, 2))
    lo, hi = max(0, (Z0 // 4 - 24) // c), (Z1 // 4 + 24) // c
    # list what exists, one request per z-y row of chunks, then fetch it
    import re
    def ls(zy):
        keys, tok, pre = [], "", f"{src[len(S3) + 1:]}/2/{zy[0]}{sep}{zy[1]}{sep}"
        while True:
            t = get(f"{S3}/?list-type=2&prefix={pre}{tok}").decode(); keys += re.findall(r"<Key>([^<]+)</Key>", t); n = re.search(r"<NextContinuationToken>([^<]+)<", t)
            if not n: return keys
            tok = "&continuation-token=" + requests.utils.quote(n[1], safe="")
    def one(key):
        p = dst / key.split(".ome.zarr/", 1)[1]
        if not p.exists(): p.parent.mkdir(parents=True, exist_ok=True); r = get(f"{S3}/{key}"); q = Path(str(p) + ".part"); q.write_bytes(r); os.replace(q, p); return len(r)
        return p.stat().st_size
    with ThreadPoolExecutor(48) as ex: keys = [k for l in ex.map(ls, [(z, y) for z in range(lo, hi + 1) for y in range(ny)]) for k in l]; size = sum(ex.map(one, keys))
    done.write_text(str(len(keys))); say(f"{ch}: {len(keys):,} blocks, {size / 1e9:.2f} GB")

if __name__ == "__main__":
    what = sys.argv[3] if len(sys.argv) > 3 else "all"
    D.mkdir(parents=True, exist_ok=True)
    if what == "all":
        import subprocess
        ps = [(w, subprocess.Popen([sys.executable, __file__, VILLA, str(D), w])) for w in ("tracks", "nx", "ny", "grad_mag")]
        (D / "umbilicus.json").write_bytes(get(UMB)); bad = [w for w, p in ps if p.wait()]
        if bad: sys.exit(f"download failed: {bad}")
        say("all downloads done")
    elif what == "tracks": tracks()
    else: lasagna(what)
