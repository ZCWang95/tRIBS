#!/usr/bin/env python3
"""Time-scheduling regression: for each TIMESTEP, the 48-h Happy Jack run must write 48 hourly
pixel rows with the same met forcing as the 3.75-min run, or stop with a clear error when the step
is incompatible with GWSTEP/METSTEP. usage: test_time_scheduling.py RESULTS_DIR"""
import csv, glob, os, sys

def main():
    R = sys.argv[1]
    def pixel(tag):
        f = glob.glob(os.path.join(R, tag + '0.pixel'))
        return list(csv.DictReader(open(f[0]))) if f else None
    def log(tag):
        return open(os.path.join(R, tag + '.log'), errors='replace').read()
    steps = ['1','2','3','3.75','4','5','6','7','7.5','10','12','15','20','30']
    ref = pixel('fix_3.75')
    rows = []
    for b in ('base', 'fix'):
        for ts in steps:
            p = pixel(f'{b}_{ts}'); L = log(f'{b}_{ts}')
            err = 'not a whole multiple' in L
            if p is None or len(p) == 0:
                rows.append((b, ts, 0, '-', '-', 'rejected' if err else 'no output')); continue
            n = len(p)
            okT = sum(1 for a, c in zip(p, ref) if abs(float(a['AirT_oC']) - float(c['AirT_oC'])) < 1e-3)
            et = sum(float(a['EvpTtrs_mm_h']) for a in p) / n
            rows.append((b, ts, n, f'{okT}/{min(n,len(ref))}', f'{et:.4f}', 'rejected' if err else ''))
    print(f"{'build':5s} {'TIMESTEP':>8s} {'rows':>5s} {'AirT=ref':>9s} {'meanET':>8s} note")
    for r in rows: print(f'{r[0]:5s} {r[1]:>8s} {r[2]:5d} {r[3]:>9s} {r[4]:>8s} {r[5]}')
    valid = {'1','2','3','3.75','5','6','7.5','10','15','30'}
    failures = []
    for build, step, n, matches, et, note in rows:
        if build != 'fix':
            continue
        if step in valid:
            times = [float(r['Time_hr']) for r in pixel(f'fix_{step}') or []]
            if times != list(range(1, 49)) or matches != '48/48' or note:
                failures.append(step)
        elif note != 'rejected' or n:
            failures.append(step)
    if failures:
        sys.exit('FAIL: TIMESTEP ' + ', '.join(failures))
    print('RESULT: PASS')


if __name__ == "__main__":
    main()
