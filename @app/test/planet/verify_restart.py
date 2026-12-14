"""Verify native planet saves across fresh macOS headless processes."""

import json
import platform
import subprocess
import sys
import tempfile
from argparse import ArgumentParser
from pathlib import Path

from restart_archives import Archives
from restart_cases import compare_save_cost, verify_pair
from terminal_boundary import terminal_option
from verify import digest

ROOT = Path(__file__).resolve().parents[3]
OUTPUT = ROOT / ".out" / "planet"
REFINEMENTS = {200: 0, 800: 1, 3200: 2}


def write_report(directory, filename, report):
    with (directory / filename).open("x") as stream:
        print(json.dumps(report, indent=2, allow_nan=False), file=stream)


def main():
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    parser.add_argument("--revision", required=True, help="commit used to build the game binary")
    parser.add_argument("--seed", type=int, choices=(42, 43), action="append", help="repeat to select seeds")
    parser.add_argument("--volumes", type=int, choices=tuple(REFINEMENTS), action="append", help="repeat to select grids")
    parser.add_argument("--measure", action="store_true", help="also repeat a matched run with and without a save")
    terminal_option(parser)
    options = parser.parse_args()
    binary = options.binary.resolve(strict=True)
    revision = subprocess.check_output(
        ["git", "rev-parse", "--verify", f"{options.revision}^{{commit}}"], cwd=ROOT, text=True
    ).strip()
    report = {"revision": revision, "gameSha256": digest(binary), "platform": platform.platform()}
    OUTPUT.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="restart-", dir=OUTPUT))
    print(directory, flush=True)
    write_report(directory, "build.json", report)
    report.update(pairs={}, dayTime=bool(options.terminal_archive))
    seeds = tuple(dict.fromkeys(options.seed or (42, 43)))
    grids = tuple(dict.fromkeys(options.volumes or REFINEMENTS))
    if options.terminal_archive and (len(seeds) != 1 or len(grids) != 1):
        parser.error("Select the terminal archive's single --seed and --volumes configuration")
    with tempfile.TemporaryDirectory(prefix="profiles-", dir=directory) as home:
        profiles = Path(home)
        for seed in seeds:
            for volumes in grids:
                label = f"{seed}-{volumes}"
                archives = Archives(profiles / label)
                first_pair = not report["pairs"]
                refinement = REFINEMENTS[volumes]
                result = verify_pair(
                    binary, directory / label, seed, refinement, archives,
                    terminal=options.terminal_archive, negative_cases=first_pair,
                    switch_grids=first_pair or volumes in (200, 800),
                )
                report["pairs"][label] = result
                write_report(directory / label, "results.json", result)
                print(f"Verified seed {seed}, {volumes} volumes, restored child {result['restoredChildQuery']}", flush=True)
                if options.measure:
                    measurement = directory / label / "measurement"
                    measurement.mkdir()
                    separate_slots = Archives(profiles / (label + "-measurement"))
                    cost = compare_save_cost(binary, measurement, separate_slots, seed, refinement)
                    result["measurement"] = cost
                    write_report(measurement, "results.json", cost)
                    print(f"Measured seed {seed}, {volumes} volumes", flush=True)
    write_report(directory, "results.json", report)


if __name__ == "__main__":
    main()
