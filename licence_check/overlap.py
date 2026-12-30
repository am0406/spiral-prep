#!/usr/bin/env python3
"""Is code of ours copied from GPL sources?  Runs of K equal tokens (comments, includes and white space removed) shared with other people's files.
overlap.py K OURS... -- NAME=DIR_OR_FILE ..."""
import re, sys, os, glob
from collections import defaultdict
i = sys.argv.index('--'); K = int(sys.argv[1]); ours = sys.argv[2:i]; ref = [a.split('=', 1) for a in sys.argv[i + 1:]]
EXT = ('.cpp', '.hpp', '.h', '.hxx', '.cc', '.c', '.py', '.pyx', '.pxd', '.cu', '.cuh')
def toks(p):
    s = open(p, encoding='utf-8', errors='ignore').read()
    if p.endswith(('.py', '.pyx', '.pxd')): s = re.sub(r'("""|\'\'\')[\s\S]*?\1', ' ', s); s = re.sub(r'#[^\n]*', ' ', s); s = re.sub(r'^\s*(import|from)\b[^\n]*', ' ', s, flags=re.M)
    else: s = re.sub(r'/\*[\s\S]*?\*/', ' ', s); s = re.sub(r'//[^\n]*', ' ', s); s = re.sub(r'^\s*#\s*\w+[^\n]*', ' ', s, flags=re.M)
    out = []; line = 1
    for m in re.finditer(r'\n|"(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])*\'|[A-Za-z_]\w*|\d[\w.]*|[^\s\w]', s):
        if m[0] == '\n': continue
        out.append(m[0])
    return out
def files(d): return [d] if os.path.isfile(d) else [f for f in glob.glob(d + '/**/*', recursive=True) if f.endswith(EXT) and os.path.isfile(f)]
def sh(t): return (tuple(t[j:j + K]) for j in range(len(t) - K + 1))
R = {}
for n, d in ref:
    m = {}
    for f in files(d):
        for x in sh(toks(f)): m.setdefault(x, f)
    R[n] = m; print(f'{n}: {len(files(d))} files, {len(m)} different runs of {K} tokens')
for f in ours:
    t = toks(f); S = list(sh(t)); line = [f'{os.path.basename(f):28s} {len(t):6d} tokens']
    ex = []
    for n, m in R.items():
        hit = [j for j, x in enumerate(S) if x in m]; cov = set()
        for j in hit: cov.update(range(j, j + K))
        line.append(f'{n} {100 * len(cov) / max(len(t), 1):.1f} %'); 
        if hit:
            a = hit[0]; runs = []; s = p = a
            for j in hit[1:] + [None]:
                if j is None or j != p + 1: runs.append((p - s + K, s)); s = j
                p = j if j is not None else p
            L, s = max(runs); ex.append(f'      longest with {n}: {L} tokens, {os.path.relpath(m[S[s]], "/")[-60:]}: ' + ' '.join(t[s:s + min(L, 34)])[:200])
    print(' | '.join(line)); print('\n'.join(ex)) if ex else None
