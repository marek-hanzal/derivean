"""Measure the production game through its private MCP socket on macOS."""

import hashlib
import json
import platform
import subprocess
import sys
import tempfile
from argparse import ArgumentParser
from pathlib import Path

from controls import no_display, resolution, restart
from readings import compare_engine
from session import observe
from views import other_seed, player_path

ROOT = Path(__file__).resolve().parents[3]
OUTPUT = ROOT / ".out" / "planet"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare_window(actual, expected):
    for key in ("start", "checkpoints", "continuation", "end"):
        assert actual[key] == expected[key], (key, actual[key], expected[key])
    for boundary in ("initial", "refined"):
        for key in ("readings", "empty"):
            assert actual[boundary][key] == expected[boundary][key], (boundary, key)


def main():
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    parser.add_argument("--engine", type=Path, default=ROOT / ".out/engine/derivean-engine-tests")
    parser.add_argument("--revision", default="HEAD", help="source commit used to build the binaries")
    parser.add_argument("--review", action="store_true", help="pause after opening startup and first globe PNGs")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--window-from", type=Path, help="compare a fresh game window with a headless output directory")
    mode.add_argument("--refined", action="store_true", help="also measure 3200 volumes")
    options = parser.parse_args()
    binary = options.binary.resolve(strict=True)
    revision = subprocess.check_output(
        ["git", "rev-parse", "--verify", f"{options.revision}^{{commit}}"], cwd=ROOT, text=True
    ).strip()
    report = {"revision": revision, "gameSha256": digest(binary), "platform": platform.platform()}
    if options.window_from:
        previous = json.loads((options.window_from / "results.json").read_text())
        assert previous["mode"] == "headless" and report["gameSha256"] == previous["gameSha256"]
        report.update(mode="window", baseline=str(options.window_from.resolve()))
    else:
        report.update(mode="headless", engineSha256=digest(options.engine), refined=options.refined)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix=report["mode"] + "-", dir=OUTPUT))
    print(directory, flush=True)
    (directory / "build.json").write_text(json.dumps(report, indent=2) + "\n")
    with observe(binary, directory / "visual", window=bool(options.window_from), review=options.review) as game:
        player = player_path(game)
        report["player"] = player
        if options.window_from:
            compare_window(player, previous["player"])
        else:
            report["otherSeed"] = other_seed(game, player)
            restart(game, player["initial"]["readings"][0])
            extra_probes = resolution(game, options.refined)
    report["visual"] = game.metrics
    if not options.window_from:
        with observe(binary, directory / "control", render=False) as control:
            no_display(control, player)
        report["control"] = control.metrics
        # Compare all historical fixed sites with direct CPU reads on the current initialization.
        checks = [(player["start"], reading) for reading in player["initial"]["readings"]]
        other = report["otherSeed"]
        checks.extend((other["start"], reading) for reading in other["readings"])
        for identity, reading in checks + extra_probes:
            filename = f"engine-{identity['seed']}-{identity['initialPointCount']}-{reading['point']}.json"
            compare_engine(options.engine.resolve(), directory, identity, reading, filename=filename)
    (directory / "results.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print("Verified", report["mode"], game.metrics, flush=True)


if __name__ == "__main__":
    main()
