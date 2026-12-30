#!/usr/bin/env python3
"""Time one command, or measure the memory of the whole job. For Linux.

  python benchmarks/job.py COMMAND ...               time on the clock and processor time of the whole job
  python benchmarks/job.py --memory COMMAND ...      the most memory that all its processes held at one moment

Memory is what the processes allocated themselves; what they share is counted once, files mapped from disk are not counted. It is
measured in a run of its own, because looking ten times a second slows the job down. The command's own output is only shown when it
fails. Exit code 2 of the grower is no failure: it means that some seeds gave no patch.
"""
import os, resource, subprocess, sys, tempfile, threading, time
a = sys.argv[1:]; memory = a[:1] == ['--memory']; a = a[memory:]
if not a: sys.exit(__doc__)

def held(session):
    kb = n = 0
    for p in os.listdir('/proc'):
        if not p.isdigit(): continue
        try:
            if int(open(f'/proc/{p}/stat').read().rsplit(')', 1)[1].split()[3]) != session: continue
            kb += sum(int(l.split()[1]) for l in open(f'/proc/{p}/smaps_rollup') if l.startswith(('Pss_Anon:', 'Pss_Shmem:'))); n += 1
        except (OSError, IndexError): pass                                               # it ended while we looked
    return kb, n
def watch():
    while job.poll() is None: best.append(held(job.pid)); best[:] = [max(best)]; time.sleep(.1)

log = tempfile.TemporaryFile(); t = time.perf_counter(); job = subprocess.Popen(a, start_new_session=True, stdout=log, stderr=log); best = [(0, 0)]
if memory: w = threading.Thread(target=watch, daemon=True); w.start()
job.wait(); t = time.perf_counter() - t; u = resource.getrusage(resource.RUSAGE_CHILDREN)
if job.returncode not in (0, 2): log.seek(0); print(log.read().decode(errors='replace')[-3000:], f'\nexit code {job.returncode}'); sys.exit(1)
print(f'{best[0][0] / 2**20:.2f} GB in {best[0][1]} processes' if memory else f'{t:.2f} s, {u.ru_utime + u.ru_stime:.2f} s of processor time', flush=True)
