"""Fast standalone verifier for the bundled Lighthouse scorer and frozen 85ec77d7 baseline (< 1 s)."""
import json
import math
import struct
import subprocess
import sys
import tempfile
from pathlib import Path
from lighthouse import KNOWN_REFERENCE_L5_GRID_SHA256, REFERENCE_GRID_SHA256, ROOT, canonical_signature, read, score
from measure import require, sha, windows

FROZEN_SHA256 = {
    'baseline_85ec77d7.json': '67d166b15e745ef43e43b372a00169499f2c47e1a4e9ca91254feeb8e90647f5',
    'reference/bands.json': '9d2f7d91fd4885c3a0b139f883d4fff5cc418ad54e295598fe75a85a95caf32a',
    'reference/design.json': 'ff484bbaa1f74d56402456e27534cdc1e84192d7f4ba466bdc9bc812479c5553',
    'reference/edges.csv': '21c422b90b1add2eed216be28db646c4a5e06f3e9bd3125826bdfb193ada19f6',
}


def verify_frozen_baseline():
    for relative_path, expected_digest in FROZEN_SHA256.items():
        actual_digest = sha(ROOT / relative_path)
        require(actual_digest == expected_digest, f"Checksum mismatch for {relative_path}: {actual_digest}")

    frozen = read(ROOT / 'baseline_85ec77d7.json')
    design = read(ROOT / 'reference/design.json')
    bands = read(ROOT / 'reference/bands.json')
    signature = frozen['signature']
    require(signature['design'] == design, 'Design mismatch vs frozen baseline')
    require(signature['conditions']['grid_sha256'] == REFERENCE_GRID_SHA256, 'Reference grid SHA mismatch')
    require(signature['bands_sha256'] == FROZEN_SHA256['reference/bands.json'], 'Bands SHA mismatch')
    require(signature['edges_sha256'] == FROZEN_SHA256['reference/edges.csv'], 'Edges SHA mismatch')

    expected_advisories = {'42': 125, '7': 150, '137': 150}
    total_checked_scores = 0
    for seed, expected_warning in expected_advisories.items():
        run = frozen['runs'][seed]
        require(run['first_warning_myr'] == expected_warning, f"First advisory mismatch for seed {seed}")
        require(len(run['windows']) == 20 and len(run['points']) == 5, f"Missing windows/points for seed {seed}")
        for age, point in run['points'].items():
            recomputed_scores, recomputed_height_distance = score(
                {'v': point['metrics'][:4], 'q': point['q']}, bands[age], design
            )
            require(recomputed_scores == point['score'], f"Score regression on frozen {seed}/{age}")
            require(math.isclose(recomputed_height_distance, point['metrics'][4], abs_tol=1e-9),
                    f"Height distance mismatch on frozen {seed}/{age}")
            delta = [round(a - b, 2) for a, b in zip(recomputed_scores, point['score'])]
            require(delta == [0.0] * 5, f"Non-zero self-delta on frozen {seed}/{age}")
            total_checked_scores += len(recomputed_scores)

    point_42_500 = frozen['runs']['42']['points']['500']
    require((point_42_500['active_cells'], point_42_500['active_groups']) == (122, 1), 'Frozen 42/500 connected area')
    require(total_checked_scores == 75, f"Expected 75 scores, got {total_checked_scores}")

    # Verify verified cross-platform L5 grid digests pair cleanly while unverified digests stay incompatible.
    arm64_signature = json.loads(json.dumps(signature))
    arm64_signature['conditions']['grid_sha256'] = next(
        digest for digest in KNOWN_REFERENCE_L5_GRID_SHA256 if digest != REFERENCE_GRID_SHA256
    )
    require(canonical_signature(arm64_signature) == canonical_signature(signature),
            'Verified macOS arm64 and Linux x86-64 L5 grid digests must pair cleanly')
    unknown_signature = json.loads(json.dumps(signature))
    unknown_signature['conditions']['grid_sha256'] = '0' * 64
    require(canonical_signature(unknown_signature) != canonical_signature(signature),
            'Unverified grid digest must remain incompatible')
    print('OK   frozen 85ec77d7 baseline checksums, 3 seeds, 15 maps, 75 zero-delta self-scores, advisories 125/150/150')
    return design, bands


def build_synthetic_export(export_root, duration_myr=500):
    cell_count = 10242
    solid_angle = 4.0 * math.pi / cell_count
    grid_bytes = bytearray()
    for cell_index in range(cell_count):
        grid_bytes.extend(struct.pack('<10d', 1.0, 0.0, 0.0, solid_angle, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0))

    seed_directory = export_root / '42'
    seed_directory.mkdir(parents=True, exist_ok=True)
    grid_path = seed_directory / 'grid0.bin'
    grid_path.write_bytes(grid_bytes)
    grid_digest = sha(grid_path)

    # Half of cells carry strain 2.0/Myr, remaining cells carry 0.0/Myr -> exact A80 = 40.0% (plateness = 0.6).
    active_count = cell_count // 2
    fields_bytes = bytearray()
    for cell_index in range(cell_count):
        elevation_meters = -500.0 + 1000.0 * (cell_index / (cell_count - 1))
        strain_rate = 2.0 if cell_index < active_count else 0.0
        buoyant_thickness = 4000.0 if cell_index < 1000 else 0.0
        fields_bytes.extend(struct.pack('<6d', elevation_meters, 2.0, 0.0, strain_rate, buoyant_thickness, 0.0))

    for age in (50, 100, 150, 200, 500):
        if age <= duration_myr:
            (seed_directory / f'fields{age}.bin').write_bytes(fields_bytes)

    mean_strain = 2.0 * (active_count / cell_count)
    a80_fraction = 0.8 * active_count / cell_count
    plateness = 1.0 - a80_fraction
    rigid_fraction = (cell_count - active_count) / cell_count
    log_lines = [
        f"D {step} {plateness:.12g} {rigid_fraction:.12g} 2.0 {mean_strain:.12g} 1e19 1e18 1e14 1e20 3e31 0 0.01"
        for step in range(1, duration_myr + 1)
    ]
    log_lines.append('END 1 0')
    (seed_directory / 'data.log').write_text('\n'.join(log_lines) + '\n', encoding='utf-8')

    manifest = {
        'revision': 'synthetic-verify',
        'seeds': [42],
        'duration_myr': duration_myr,
        'conditions': {
            'mantle_level': 3,
            'surface_level': 5,
            'step_myr': 1,
            'water': 'dry',
            'cells': cell_count,
            'grid_sha256': grid_digest,
            'fixture': 'evolveSeed42RealPlanet-default-v1',
        },
    }
    (export_root / 'run.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    return grid_digest


def verify_cli_and_guards(design, bands):
    with tempfile.TemporaryDirectory() as temporary_directory:
        workspace = Path(temporary_directory)
        export_root = workspace / 'export'
        grid_digest = build_synthetic_export(export_root, duration_myr=500)
        report_directory = workspace / 'report'

        def run_cli(*extra_args, expected_status=0):
            process = subprocess.run(
                [sys.executable, '-B', str(ROOT / 'lighthouse.py'),
                 '--input', str(export_root),
                 '--reference', str(ROOT / 'reference'),
                 '--out', str(report_directory),
                 *extra_args],
                capture_output=True,
                text=True,
            )
            require(process.returncode == expected_status,
                    f"Expected status {expected_status}, got {process.returncode}: {process.stderr}")
            if expected_status == 0:
                return read(report_directory / 'lighthouse.json')
            require('MEASUREMENT_ERROR' in process.stderr, f"Missing MEASUREMENT_ERROR marker: {process.stderr}")
            return None

        # Default strict grid SHA check must reject synthetic grid mismatch.
        run_cli(expected_status=2)

        # Self-comparison with matching synthetic reference grid SHA yields exact zero deltas.
        baseline_data = run_cli('--reference-grid-sha256', grid_digest)
        baseline_path = workspace / 'synthetic_baseline.json'
        baseline_path.write_text(json.dumps(baseline_data, indent=2) + '\n', encoding='utf-8')

        paired = run_cli('--baseline', str(baseline_path), '--reference-grid-sha256', grid_digest)
        require(paired['comparison'] == 'paired', 'Expected paired self-comparison')
        for age, point in paired['runs']['42']['points'].items():
            require(point['delta'] == [0.0] * 5, f"Non-zero self-comparison delta at {age}")

        # 200-Myr slice from 500-Myr export pairs cleanly and keeps 50/100/150/200 Myr.
        short = run_cli('--baseline', str(baseline_path), '--until', '200', '--reference-grid-sha256', grid_digest)
        require(short['comparison'] == 'paired', 'Expected paired 200-Myr slice')
        require(list(short['runs']['42']['points'].keys()) == ['50', '100', '150', '200'], 'Expected 4 short ages')

        # Incompatible reference hides deltas without crashing.
        altered_baseline = read(baseline_path)
        altered_baseline['signature']['design']['version'] = 'different'
        altered_path = workspace / 'altered_baseline.json'
        altered_path.write_text(json.dumps(altered_baseline) + '\n', encoding='utf-8')
        incompatible = run_cli('--baseline', str(altered_path), '--until', '200', '--reference-grid-sha256', grid_digest)
        require(incompatible['comparison'] == 'incompatible', 'Expected incompatible baseline')
        require(all(pt['delta'] == [None] * 5 for pt in incompatible['runs']['42']['points'].values()),
                'Deltas must be None on incompatible baseline')

        # Missing input directory must fail with status 2.
        missing = subprocess.run(
            [sys.executable, '-B', str(ROOT / 'lighthouse.py'),
             '--input', str(workspace / 'missing'),
             '--out', str(report_directory)],
            capture_output=True, text=True,
        )
        require(missing.returncode == 2 and 'MEASUREMENT_ERROR' in missing.stderr, 'Missing input guard failed')

        # Corrupt snapshot size must fail with status 2.
        saved_fields50 = (export_root / '42/fields50.bin').read_bytes()
        (export_root / '42/fields50.bin').write_bytes(b'corrupt')
        run_cli('--reference-grid-sha256', grid_digest, expected_status=2)

        # NaN inside snapshot must fail with status 2.
        nan_bytes = bytearray(saved_fields50)
        nan_bytes[:8] = struct.pack('<d', float('nan'))
        (export_root / '42/fields50.bin').write_bytes(nan_bytes)
        run_cli('--reference-grid-sha256', grid_digest, expected_status=2)
        (export_root / '42/fields50.bin').write_bytes(saved_fields50)

        # Incomplete run (missing END 1 0) must fail with status 2.
        log_path = export_root / '42/data.log'
        original_log = log_path.read_text(encoding='utf-8')
        log_path.write_text('\n'.join(original_log.splitlines()[:-1]) + '\n', encoding='utf-8')
        run_cli('--reference-grid-sha256', grid_digest, expected_status=2)
        log_path.write_text(original_log, encoding='utf-8')

    print('OK   CLI self-comparison, 200-Myr slice, incompatible/missing/corrupt/NaN/incomplete guards')

    # Edge-case contract checks: zero strain / zero speed, 2-low-window + recovery, zero reference denominator.
    target_50 = bands['50']
    zero_scores, _ = score({'v': [None, None, 0.0, 0.0], 'q': target_50['qband'][1]}, target_50, design)
    require(zero_scores[:3] == [None, None, 0.0] and zero_scores[-1] == 100.0, f"Unexpected zero-motion scores: {zero_scores}")

    rows = [[1.0] * 12 for _ in range(125)]
    for step_index in range(50, 100):
        rows[step_index][3] = 0.01
        rows[step_index][5] = 0.01
    advisories = [window['alert'] for window in windows(rows, design)]
    require(advisories == [False, False, False, True, False], f"Expected 2-low + recovery alerts, got {advisories}")

    for row in rows:
        row[3] = 0.0
    zero_ref_windows = windows(rows, design)
    require(not any(window['alert'] for window in zero_ref_windows), 'Zero reference denominator must not trigger alert')
    require(all(window['ratio'][0] is None for window in zero_ref_windows), 'Zero reference ratio must be None')
    print('OK   zero strain/speed, two consecutive low windows + recovery, zero denominator guard')


if __name__ == '__main__':
    design_config, reference_bands = verify_frozen_baseline()
    verify_cli_and_guards(design_config, reference_bands)
