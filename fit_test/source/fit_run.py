"""One spiral fit with villa's own code, plus: a timed trial, copies to Google Drive every few minutes, a stop time.
usage: fit_run.py VILLA_SPIRAL_FITTING DATASET OUT_FOLDER DRIVE_FOLDER patches|none STEPS SAVE_MINUTES STOP_AT(unix time) [trial]
trial: load everything, take STEPS steps, write trial.json, stop."""
import json, os, resource, sys, time, zlib
T0 = time.time()
VILLA, DATA, OUT, DRIVE, ARM, STEPS, EVERY, STOP = sys.argv[1:9]; STEPS, EVERY, STOP = int(STEPS), float(EVERY) * 60, float(STOP); TRIAL = "trial" in sys.argv[9:]
os.chdir(VILLA); sys.path.insert(0, VILLA); os.environ.setdefault("WANDB_MODE", "disabled")
if os.environ.get("FIT_ON_CPU"): sys.path.insert(0, os.environ["FIT_ON_CPU"]); import cpu_shim                      # only for tests without a graphics card
import torch
import fit_spiral as F
from spiral_helpers import get_spiral_yxs
from fit_session import conventional_input_paths, load_scroll_spec
Z0, Z1 = 8500, 9500
CFG = {"z_begin": Z0, "z_end": Z1, "optimizer_num_training_steps": STEPS, "optimizer_random_seed": 1, "input_use_tracks": True, "input_use_verified_patches": ARM == "patches",
       **{f"input_use_{k}": False for k in ("fibers", "pcl_drawn_control_points", "fiber_directions", "winding_inference", "pcl_absolute", "pcl_same_winding", "pcl_relative", "outer_shell")}}
CFG |= json.loads(os.environ.get("FIT_EXTRA", "{}"))
KEYS = tuple("sample_count_" + k for k in ("patches_per_step", "patches_per_step_for_dt", "relative_winding_pcls", "absolute_winding_pcls", "unattached_pcls_per_step", "tracks_per_step", "dense_normal_points",
       "fiber_direction_points", "winding_model_relative_pairs", "winding_model_density_pairs", "regularisation_points", "shell_samples"))          # the list in villa's own command line

def state(done, **k):
    p = f"{DRIVE}/state_{ARM}.json"; t = json.dumps(dict(done=done, steps=STEPS, time=time.time(), **k))
    with open(p, "w") as f: f.write(t); f.flush(); os.fsync(f.fileno())

def newest():
    """the newest complete copy on Drive (two copies take turns, so one is always whole)"""
    best = None
    for s in "ab":
        try: m = json.load(open(f"{DRIVE}/save_{ARM}_{s}.json")); ok = m["steps"] == STEPS and os.path.getsize(f"{DRIVE}/save_{ARM}_{s}.ckpt") == m["bytes"]
        except (OSError, ValueError, KeyError): continue
        if ok and (best is None or m["done"] > best[1]["done"]): best = (s, m)
    return best

class Done(Exception): pass

class Fit(F.FitContext):
    last, turn, first, slow, writer = T0, "a", None, 0.0, None
    def step(self, i):
        now = time.time()
        if self.first is None: self.first, self.last, self.t_load = i, now, now - T0; print(f"loaded in {now - T0:.0f} s, starting at step {i} of {STEPS}", flush=True)
        if TRIAL and i == self.first + STEPS // 5: torch.cuda.synchronize(); self.t_warm = time.time()               # the first fifth warms up and is not timed
        if now > STOP and not TRIAL: self.copy(i); print(f"STOPPED for time at step {i} of {STEPS}", flush=True); os._exit(75)
        r = super().step(i)
        if (i + 1) % 100 == 0 and not TRIAL:
            left = (STEPS - i - 1) * (time.time() - self.t_go) / (i + 1 - self.first) if hasattr(self, "t_go") else float("nan"); print(f"step {i + 1} of {STEPS}, about {left / 60:.0f} min left", flush=True)
        if not hasattr(self, "t_go"): self.t_go = time.time()
        return r
    def _maybe_save_headless_checkpoint(self, done):
        if not TRIAL and time.time() - self.last > EVERY and done < STEPS: self.copy(done); self.last = time.time()
    def copy(self, done):
        t = time.time(); s = self.turn; tmp = f"{OUT}/now.ckpt"; os.makedirs(OUT, exist_ok=True); torch.save(self._checkpoint_payload(done), tmp)
        dst = f"{DRIVE}/save_{ARM}_{s}"
        try: os.remove(dst + ".json")
        except FileNotFoundError: pass
        # written in place: replacing a file would fill Drive's bin
        with open(tmp, "rb") as a, open(dst + ".ckpt", "r+b" if os.path.exists(dst + ".ckpt") else "wb") as b:
            while x := a.read(1 << 24): b.write(x)
            b.truncate(); b.flush(); os.fsync(b.fileno()); n = b.tell()
        with open(dst + ".json", "w") as f: json.dump(dict(done=done, steps=STEPS, bytes=n), f)
        self.turn = "b" if s == "a" else "a"; state(done); print(f"saved to Drive at step {done} ({n / 1e6:.0f} MB, {time.time() - t:.0f} s)", flush=True)
    def _save_model(self, suffix, completed_iterations=None):
        """The end of the fit. The model's own surfaces (never the version with the patches pasted in), windings 10 to 129 for both fits."""
        if TRIAL: raise Done()
        import numpy as np
        t = time.time(); self.copy(STEPS); step, margin = self.config["output_step_size"], self.config["model_flow_bounds_z_margin"]
        with torch.inference_mode():
            by = get_spiral_yxs(130, self.dr_per_winding, step, group_by_winding=True); n = [len(y) for y in by]; yx = torch.cat(by); z = torch.arange(Z0 - margin, Z1 + margin, step, dtype=torch.float32, device=yx.device)
            q = torch.cat([z[:, None, None].expand(-1, len(yx), 1), yx[None].expand(len(z), -1, 2)], -1); p = torch.cat([self.slice_to_spiral_transform.inv(c) for c in q.reshape(-1, 3).split(65536)]).reshape(q.shape)
            p[(p[..., 0] < Z0) | (p[..., 0] >= Z1)] = -1; p = p.cpu().numpy().astype(np.float32)[..., ::-1]
        o = np.r_[0, np.cumsum(n)]; g = {f"w{w:03d}": p[:, o[w]:o[w + 1]].transpose(2, 0, 1) for w in range(10, 130) if n[w] > 1}; np.savez_compressed(f"{OUT}/surfaces.npz", **g)
        with open(f"{OUT}/surfaces.npz", "rb") as a, open(f"{DRIVE}/surfaces_{ARM}.npz", "wb") as b: b.write(a.read()); b.flush(); os.fsync(b.fileno())
        state(STEPS, finished=True, digest=self.model_state_digest())
        for s in "ab":                                                             # the 1 GB copies are no longer needed; emptied, not deleted, so they don't fill Drive's bin
            if os.path.exists(f"{DRIVE}/save_{ARM}_{s}.ckpt"): open(f"{DRIVE}/save_{ARM}_{s}.ckpt", "wb").close()
        print(f"fit finished: {len(g)} surfaces saved in {time.time() - t:.0f} s; {time.time() - T0:.0f} s in this run", flush=True); os._exit(0)

if __name__ == "__main__":                                             # villa reads the patches in helper processes that import this file again
    spec = load_scroll_spec(DATA, None); paths = conventional_input_paths(DATA, spec); cfg = F.Config().as_dict(); cfg.update(CFG); F.scale_and_split_counts(cfg, Z0, Z1, KEYS, world_size=1)
    ctx = F.DistributedContext.from_env(); os.makedirs(OUT, exist_ok=True); resume = None
    if not TRIAL and (b := newest()): resume = f"{DRIVE}/save_{ARM}_{b[0]}.ckpt"; print(f"going on from the copy at step {b[1]['done']}", flush=True)
    F.wandb.init(mode="disabled")
    fit = Fit(F.FitConfig(cfg), scroll=spec, paths=paths, progress=None, resume_path=resume, run_dir=OUT, cache_dir=os.environ.get("FIT_SPIRAL_CACHE_DIR"), dist_context=ctx)
    if resume and b[0] == "a": fit.turn = "b"
    if TRIAL:
        try: fit.run()
        except Done: pass
        torch.cuda.synchronize(); n = STEPS - STEPS // 5; e = time.time(); r = dict(steps=STEPS, s_per_step=(e - fit.t_warm) / n, s_warm=fit.t_warm - fit.t_go, s_load=fit.t_load, gpu_gb=torch.cuda.max_memory_allocated() / 1e9, ram_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, params=sum(p.numel() for p in fit.dist_grad_params))
        json.dump(r, open(f"{DRIVE}/trial_{ARM}.json", "w")); print(r, flush=True); os._exit(0)
    fit.run()
