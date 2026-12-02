#!/usr/bin/env python3
"""Run one tRIBS case with keyword overrides.

usage: runcase.py BINARY BENCH_DIR BASE_IN OUT_PREFIX [KEY=VALUE ...] [--mpi N] [--timeout SEC] [--env K=V]

The .in file is copied with each KEY's value line replaced (KEY line must exist unless
value is given as +KEY=VALUE, which appends). OUT_PREFIX becomes OUTFILENAME (relative to
BENCH_DIR). Prints exit status, wall time and the log path.
"""
import os, subprocess, sys, time

def main():
    a = sys.argv[1:]
    binary, bench, base_in, outp = a[:4]
    rest = a[4:]
    mpi = None; timeout = None; env = dict(os.environ); over = []
    i = 0
    while i < len(rest):
        if rest[i] == '--mpi': mpi = int(rest[i + 1]); i += 2; continue
        if rest[i] == '--timeout': timeout = float(rest[i + 1]); i += 2; continue
        if rest[i] == '--env':
            k, v = rest[i + 1].split('=', 1); env[k] = v; i += 2; continue
        over.append(rest[i]); i += 1
    over.append('OUTFILENAME=' + outp)
    lines = open(os.path.join(bench, base_in)).read().split('\n')
    for o in over:
        k, v = o.split('=', 1)
        app = k.startswith('+'); k = k.lstrip('+')
        idx = [j for j, l in enumerate(lines) if l.split(':')[0].strip() == k]
        if idx:
            lines[idx[0] + 1] = v
        elif app:
            lines += ['', k + ':', v, '']
        else:
            sys.exit('keyword not found: ' + k)
    os.makedirs(os.path.join(bench, os.path.dirname(outp)), exist_ok=True)
    infile = outp + '.in'
    open(os.path.join(bench, infile), 'w').write('\n'.join(lines))
    cmd = ([ 'mpirun', '--oversubscribe', '-np', str(mpi)] if mpi else []) + [binary, infile]
    log = os.path.join(bench, outp + '.log')
    t0 = time.time()
    try:
        with open(log, 'w') as f:
            rc = subprocess.run(cmd, cwd=bench, stdout=f, stderr=subprocess.STDOUT, env=env, timeout=timeout).returncode
    except subprocess.TimeoutExpired:
        rc = 'TIMEOUT'
    print(f'rc={rc} wall={time.time() - t0:.1f}s log={log}')
    if rc == 'TIMEOUT':
        return 124
    return 128 - rc if rc < 0 else rc

if __name__ == '__main__':
    sys.exit(main())
