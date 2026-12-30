"""The steps of the notebook. Everything that must survive a cut lives in DRIVE."""
import json, os, re, shutil, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("BAND_WORK", "/content/work"); DRIVE = os.environ.get("BAND_DRIVE", "/content/drive/MyDrive/spiral_patch_test")
SHA = "6bbe6e211c56079c763440105b299463a0c8e6d6"; SF = f"{W}/villa/spiral-fitting"; PY = os.environ.get("BAND_PY", f"{SF}/.venv/bin/python"); DS = f"{W}/ds"
MARKS = "https://raw.githubusercontent.com/Jashann/vesuvius-scrolling/4f4997adcccaa9124ab5af02605233f7e3388c69/data/gold/gold0826_heldout8.json"
TARGET, LIMIT, AFTER, MARGIN, SAVE_EVERY, MIN_STEPS, MAX_STEPS = 165, 175, 12, .92, 5, 1500, 12000        # minutes, minutes, minutes, share, minutes, steps, steps
START = time.time(); mins = lambda: (time.time() - START) / 60
class Stop(Exception):
    def _render_traceback_(self): print(f"\nSTOPPED: {self}", file=sys.stderr); return []
def say(*a): print(f"[{mins():5.1f} min]", *a, flush=True)

def sh(cmd, log, show=None, **env):
    """run a command, keep all its output in a file, show only the lines that matter"""
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace", env={**os.environ, "PYTHONUNBUFFERED": "1", **env}, shell=isinstance(cmd, str))
    try:
        with open(f"{W}/{log}.log", "a") as f:
            for l in p.stdout:
                f.write(l); l = re.split("[\r]", l.rstrip("\n"))[-1]; l = re.sub(r"^.*it/s\]|^.*s/it\]", "", l)
                if show and re.search(show, l): say(l.strip()[:200])
        rc = p.wait()
    except BaseException: p.kill(); p.wait(); raise                      # the stop button must not leave a fit running on the card
    if rc:
        try: shutil.copy(f"{W}/{log}.log", f"{DRIVE}/{log}.log")
        except OSError: pass
    return rc

def fail(what, log): print(open(f"{W}/{log}.log", errors="replace").read()[-2500:]); raise Stop(f"{what} The full output is in Drive, {os.path.basename(DRIVE)}/{log}.log. Send me that file.")

def setup():
    os.makedirs(W, exist_ok=True); os.makedirs(DRIVE, exist_ok=True)
    if not os.environ.get("BAND_TEST"):
        g = subprocess.run("nvidia-smi --query-gpu=name,memory.total --format=csv,noheader", shell=True, capture_output=True, text=True).stdout.strip()
        if not g: raise Stop("There is no graphics card. In the menu: Runtime, Change runtime type, T4 GPU, Save. Then Run all again.")
        say("graphics card:", g); free = shutil.disk_usage("/content/drive/MyDrive").free / 1e9
        if free < 3 and not os.path.exists(f"{DRIVE}/result.json"): raise Stop(f"Google Drive has {free:.1f} GB free; the safety copies need 3 GB.")
        free = shutil.disk_usage("/content").free / 1e9
        if free < 20: raise Stop(f"The Colab disk has only {free:.0f} GB free, 20 GB are needed. Runtime, Disconnect and delete runtime, then Run all.")
        say("installing villa's fit (about 5 to 8 minutes)"); ok = os.path.exists(f"{W}/installed") or not sh(f"""set -e; cd {W}; [ -d villa/.git ] || git clone -q --filter=blob:none --no-checkout https://github.com/ScrollPrize/villa.git villa
cd villa; git sparse-checkout set --cone spiral-fitting vesuvius/src; git checkout -q {SHA}; pip install -q uv; cd spiral-fitting; uv sync -q; {PY} -c 'import torch, tracks; assert torch.cuda.is_available(); from vc_spiral import track_store; print("ready, torch", torch.__version__)'""", "setup", "ready")
        if not ok: fail("Installing villa's fit didn't work.", "setup")
        open(f"{W}/installed", "w").close()
    say("setup done")

def data():
    if not os.path.exists(f"{W}/data_ok"):
        if sh([PY, f"{HERE}/band_data.py", SF, DS], "data", r"^\["): fail("A download didn't work. Run all again; it goes on where it stopped.", "data")
        if sh([PY, f"{SF}/pack_resident_pools.py", f"{DS}/lasagna_inputs", "--normal-group", "2", "--io-threads", "16"], "data", "done in"): fail("Packing the normals didn't work.", "data")
        if sh([sys.executable, f"{HERE}/sets.py", DS, f"{HERE}/band.patches"], "data", "unpacked"): fail("Unpacking the patches didn't work.", "data")
        open(f"{W}/data_ok", "w").close()
    say("data ready")

def fit(arm, steps, stop, *more): return [PY, "-W", "ignore", f"{HERE}/fit_run.py", SF, f"{DS}_{arm}", f"{W}/out_{arm}", DRIVE, arm, str(steps), str(SAVE_EVERY), str(stop), *more]

def estimate():
    p = f"{DRIVE}/plan.json"
    if os.path.exists(p): r = json.load(open(p)); say(f"going on with the plan made earlier: {r['steps']:,} steps for each fit"); return r["steps"]
    n = int(os.environ.get("BAND_TRIAL", 100)); say(f"timing the first {n} steps of the fit with patches")
    if sh(fit("patches", n, 9e9, "trial"), "trial", "^loaded in|^kept"): fail("The timed trial didn't work.", "trial")
    t = json.load(open(f"{DRIVE}/trial_patches.json")); left = (TARGET - mins() - AFTER) * MARGIN; steps = int(os.environ.get("BAND_STEPS", 0)) or min(MAX_STEPS, int(left * 60 / 2 / t["s_per_step"] // 100 * 100)); each = steps * t["s_per_step"] / 60
    say(f"trial: {1 / t['s_per_step']:.2f} steps a second; loading took {t['s_load']:.0f} s; {t['gpu_gb']:.1f} GB of the card's memory and {t['ram_gb']:.1f} GB of memory used")
    print(f"\n  ESTIMATE: {steps:,} steps for each fit, about {each:.0f} minutes each. Everything finished about {mins() + 2 * each / MARGIN + AFTER:.0f} minutes after the start.\n", flush=True)
    if steps < MIN_STEPS and not os.environ.get("BAND_TEST"): raise Stop(f"This card manages only {steps:,} steps for each fit in the time. The rule needs {MIN_STEPS:,}. Nothing more is run. Tell me this number.")
    json.dump(dict(steps=steps, trial=t), open(p, "w")); time.sleep(0 if os.environ.get("BAND_TEST") else 20); return steps

def fits(steps):
    for arm, name in (("patches", "WITH our patches"), ("none", "WITHOUT patches")):
        if os.path.exists(f"{DRIVE}/surfaces_{arm}.npz") and json.load(open(f"{DRIVE}/state_{arm}.json")).get("finished"): say(f"the fit {name} is already finished"); continue
        say(f"fit {name}: {steps:,} steps"); rc = sh(fit(arm, steps, START + 60 * (LIMIT - 6)), f"fit_{arm}", "^step |^saved|^going on|^loaded in|^STOPPED|^fit finished|^kept")
        if rc == 75: raise Stop("The time for today is used up. Everything is saved in Drive. Open the notebook again tomorrow and choose Run all; it goes on from here.")
        if rc: fail(f"The fit {name} stopped with an error. Run all again; it goes on from the last copy.", f"fit_{arm}")

def result(steps):
    m = f"{W}/marks.json"; ok = not sh(["curl", "-sfL", "-o", m, MARKS], "judge"); r = subprocess.run([sys.executable, "-W", "ignore", f"{HERE}/judge.py", DRIVE, f"{HERE}/holdout.bin", f"{HERE}/band.patches", m if ok else "-", str(steps)], capture_output=True, text=True)
    if r.returncode: print(r.stderr[-2500:]); raise Stop("Scoring didn't work. Both fits are saved in Drive. Send me the text above.")
    print("\n" + r.stdout); say(f"done. The small results file is in your Google Drive: {os.path.basename(DRIVE)}/result.json (the same five lines are in summary.txt)")
