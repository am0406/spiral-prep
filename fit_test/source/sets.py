"""two dataset folders that differ only in the patches. usage: sets.py DATASET PATCH_FILES..."""
import json, os, sys
import patchset
D = sys.argv[1]; Z0, Z1 = 8500, 9500
for arm in ("none", "patches"):
    R = f"{D}_{arm}"; os.makedirs(R, exist_ok=True)
    for e in ("tracks", "lasagna_inputs", "umbilicus.json"):
        if not os.path.lexists(f"{R}/{e}"): os.symlink(f"{D}/{e}", f"{R}/{e}")
    for f in ("abs_winding", "same_windings", "relative_windings"): json.dump({"vc_pointcollections_json_version": "1", "collections": {}}, open(f"{R}/{f}.json", "w"))
    json.dump({"schema_version": 1, "name": "PHerc0826band", "voxel_size_um": 9.362, "spiral_outward_sense": "CW", "normal_zarr_group": "2", "lasagna_scale": 4,
               "paths": {"tracks_dbm": "tracks/band.dbm", "normal_x": "lasagna_inputs/PHerc0826_nx.ome.zarr", "normal_y": "lasagna_inputs/PHerc0826_ny.ome.zarr", "gradient_magnitude": "lasagna_inputs/PHerc0826_grad_mag.ome.zarr"}}, open(f"{R}/spiral-scroll.json", "w"))
n = sum(patchset.unpack(p, f"{D}_patches/verified_patches") for p in sys.argv[2:]); print(n, "patches unpacked")
