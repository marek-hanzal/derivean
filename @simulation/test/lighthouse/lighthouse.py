"""Non-gating score report for the demo-1 test export. No project build or third-party packages."""
import argparse
import csv
import json
import math
import statistics
import sys
from pathlib import Path
from measure import geometry, require, series, sha, snapshot, windows

ROOT = Path(__file__).resolve().parent
# Verified L5 Voronoi surface grid digests for identical engine code across IEEE-754 FMA/libm platforms
# (same 10,242 cells, byte-identical 30,720 reference/edges.csv topology, < 1e-13 coordinate/solid-angle parity).
REFERENCE_GRID_SHA256 = '0d862cbbb1d738dfd0d0b76b3d89008cf4432601abad858cdda3172b81a1aaa0'
KNOWN_REFERENCE_L5_GRID_SHA256 = frozenset({
    '0d862cbbb1d738dfd0d0b76b3d89008cf4432601abad858cdda3172b81a1aaa0',  # Linux x86-64 GCC 14.2 (85ec77d7)
    'db827c7c231a55a49cd9fe3326183939264c468b84365781a67f2e22e2fac941',  # macOS arm64 Apple Clang
})
METRICS = ['A80_pct', 'largest_quiet_pct', 'v_cm_year', 'H_km', 'height_outside_m']
SCORES = ['A80', 'quiet', 'speed', 'H', 'height']
RATIOS = ['relative_v', 'relative_strain', 'relative_subduction', 'relative_heat', 'relative_U']


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def outside(x, a, b):
    return max(0., a - x, x - b)


def canonical_signature(signature):
    normalized = json.loads(json.dumps(signature))
    conditions = normalized.get('conditions', {})
    if conditions.get('grid_sha256') in KNOWN_REFERENCE_L5_GRID_SHA256:
        conditions['grid_sha256'] = 'derivean-l5-verified-grid-v1'
    return normalized


def score(s, t, c):
    v = s['v']
    low, _, high = t['vband']
    require(len(low) == len(high) == 4 and low[2] > 0, "Invalid metric bands")
    require(len(t['qband'][0]) == len(t['qband'][2]) == len(s['q']) == 100, "Invalid height quantiles")
    ds = [None if x is None else outside(x, low[i], high[i]) for i, x in enumerate(v)]
    ds[2] = outside(math.log2(v[2]), math.log2(low[2]), math.log2(high[2])) if v[2] > 0 else None
    ds.append(statistics.mean(outside(z, lo, hi) for z, lo, hi in zip(s['q'], t['qband'][0], t['qband'][2])))
    out = [None if d is None else round(100 * 2**(-d / scale), 2) for d, scale in zip(ds, c['half_score_scale'])]
    if v[2] == 0:
        out[2] = 0.
    return out, ds[-1]


def measure(source, ref, prev=None, horizon=None, allowed_grid_sha256=KNOWN_REFERENCE_L5_GRID_SHA256):
    run, c, target = read(source / 'run.json'), read(ref / 'design.json'), read(ref / 'bands.json')
    condition = run['conditions']
    require((condition['mantle_level'], condition['surface_level'], condition['step_myr'],
             condition['cells'], condition['water']) == (3, 5, 1, 10242, 'dry'),
            'This reference requires dry L3/L5 and dt=1 Myr')
    if allowed_grid_sha256 is not None:
        require(condition['grid_sha256'] in allowed_grid_sha256, 'Reference grid mismatch')
    require(len(set(run['seeds'])) == len(run['seeds']) > 0, 'Missing or duplicate seeds')
    horizon = horizon or run['duration_myr']
    require(horizon in (200, 500) and horizon <= run['duration_myr'], 'Expected 200 or 500 Myr')
    signature = dict(method='demo-1-score-v1', conditions=condition, design=c,
                     bands_sha256=sha(ref / 'bands.json'), edges_sha256=sha(ref / 'edges.csv'))
    compatible = prev is not None and canonical_signature(prev.get('signature', {})) == canonical_signature(signature)
    comparison = 'none' if prev is None else ('paired' if compatible else 'incompatible')
    result = dict(revision=run['revision'], duration_myr=horizon, signature=signature,
                  baseline=prev.get('revision') if prev else None, comparison=comparison, runs={})
    for seed in map(str, run['seeds']):
        folder = source / seed
        area, adj = geometry(folder, ref / 'edges.csv', condition)
        rows = series(folder, run['duration_myr'])[:horizon]
        w = windows(rows, c)
        runout = dict(first_warning_myr=next((x['t'] for x in w if x['alert']), None), windows=w, points={})
        for age in c['ages']:
            if age > horizon:
                continue
            t = str(age)
            pt = snapshot(folder / f'fields{t}.bin', area, adj)
            a80 = pt['v'][0]
            require(a80 is None or abs(a80 - 100 * (1 - rows[age - 1][1])) < .001, f"A80 vs ledger: {seed}/{t}")
            require(math.isclose(pt['v'][2], rows[age - 1][3], abs_tol=1e-6), f"RMS vs ledger: {seed}/{t}")
            sc, dist = score(pt, target[t], c)
            old = prev['runs'].get(seed, {}).get('points', {}).get(t) if compatible else None
            delta = [round(x - y, 2) if x is not None and y is not None else None
                     for x, y in zip(sc, old['score'])] if old else [None] * 5
            m = next(j for j in w if j['t'] == age)
            runout['points'][t] = dict(metrics=pt['v'] + [dist], score=sc, delta=delta,
                                       active_cells=pt['active_cells'], active_groups=pt['active_groups'],
                                       q=pt['q'], activity=m)
        result['runs'][seed] = runout
    return result


def emit(data, output):
    output.mkdir(exist_ok=True, parents=True)
    (output / 'lighthouse.json').write_text(
        json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    with (output / 'lighthouse.csv').open('w', newline='', encoding='utf-8') as f, \
         (output / 'windows.csv').open('w', newline='', encoding='utf-8') as win:
        wr, ww = csv.writer(f), csv.writer(win)
        wr.writerow(['seed', 'age_Myr', *METRICS, *[k + '_score' for k in SCORES], *RATIOS, 'warning',
                     *['delta_' + k for k in ['A80', 'quiet', 'v', 'H', 'height']], 'A80_cells', 'A80_components'])
        ww.writerow(['seed', 'end_Myr', 'v_cm_year', 'strain_per_Myr', 'sub_kg_per_Myr', 'convective_W', 'U_J',
                     *RATIOS, 'low', 'advisory'])
        for seed, run in data['runs'].items():
            print(f"Seed {seed} | first advisory (Myr) = {run['first_warning_myr'] or 'N/A'}")
            for age, x in run['points'].items():
                a = x['activity']
                flag = 'ADVISORY' if a['alert'] else ''
                wr.writerow([seed, age, *x['metrics'], *x['score'], *a['ratio'], flag, *x['delta'],
                             x['active_cells'], x['active_groups']])
                print(' ', age, 'Myr | scores', x['score'], '| delta', x['delta'], flag)
            for w in run['windows']:
                ww.writerow([seed, w['t'], *w['values'], *w['ratio'], int(w['low']), int(w['alert'])])
    print("Comparison =", data['comparison'], "| N/A = empty CSV field")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, default=Path('.out/lighthouse/short'))
    parser.add_argument('--reference', type=Path, default=ROOT / 'reference')
    parser.add_argument('--baseline', type=Path)
    parser.add_argument('--out', type=Path, default=Path('.out/lighthouse/report'))
    parser.add_argument('--until', type=int, choices=(200, 500))
    parser.add_argument('--reference-grid-sha256', type=str, default=None)
    args = parser.parse_args()
    resolved_out = args.out.resolve()
    require(resolved_out != ROOT.resolve() and resolved_out != (ROOT / 'reference').resolve(),
            'Use a dedicated folder for output')
    if args.baseline:
        require(args.baseline.resolve() != (resolved_out / 'lighthouse.json').resolve(),
                'Do not overwrite baseline')
    allowed_digests = frozenset({args.reference_grid_sha256}) if args.reference_grid_sha256 else KNOWN_REFERENCE_L5_GRID_SHA256
    result = measure(args.input, args.reference, read(args.baseline) if args.baseline else None,
                     args.until, allowed_digests)
    emit(result, args.out)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, TypeError, KeyError, IndexError, ArithmeticError) as error:
        print("MEASUREMENT_ERROR", error, file=sys.stderr)
        sys.exit(2)
