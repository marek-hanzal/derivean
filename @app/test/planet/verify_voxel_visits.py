"""Verify native voxel visits through the private production game socket on macOS."""

import platform
import subprocess
import sys
import tempfile
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path

from boundaries import SHORT_STEP_COUNT, SHORT_STEP_SECONDS, advance, origin, sample, start, wait_for
from planet_interfaces import child_coverage
from restart_archives import Archives
from restart_storage import STORAGE_TOOLS, load
from restart_views import match
from session import observe
from terminal_boundary import enter_terminal, terminal_option
from verify import digest
from verify_restart import REFINEMENTS, ROOT, write_report
from voxel_archives import compare, retain
from voxel_sites import SITES, visit_sites

VISIT_STEP = 5
LOCAL_TOOLS = ("game_set_local_view", "game_query_local")


def continue_planet(game, state, archives, route, sites, terminal):
    state = advance(game, state, 1)
    next_deep_time = retain(game, archives, f"{route}-next-deep", state)
    if not terminal:
        return {"next-deep": next_deep_time}, {}
    state = enter_terminal(game, archives, terminal, route, state)
    day = wait_for(game, game.call("game_enter_day_time"))
    sample(day, day_seconds=0)
    assert day["runIdentity"] == state["runIdentity"], (day, state)
    day_entry = retain(game, archives, f"{route}-day-entry", day)
    day_visits = visit_sites(game, day, sites, day_seconds=0) if sites else {}
    later = wait_for(game, game.call("game_advance_day_time", **origin(day), numerator="1", denominator="128"))
    sample(later, day_seconds=Fraction(1, 128))
    assert later["runIdentity"] == day["runIdentity"] and int(later["revision"]) == int(day["revision"]) + 1, later
    next_day_time = retain(game, archives, f"{route}-next-day", later)
    return {"next-deep": next_deep_time, "day-entry": day_entry, "next-day": next_day_time}, day_visits


def verify_pair(binary, directory, seed, refinement, archives, window, terminal):
    directory.mkdir()
    required = {"required_tools": (*STORAGE_TOOLS, *LOCAL_TOOLS), "environment": archives.environment}
    settings = {"seed": seed, "refinement": refinement, "count": SHORT_STEP_COUNT, "target": VISIT_STEP}
    results = {}
    with observe(binary, directory / "control", render=False, **required) as control:
        control_state = start(control, **settings)
        assert control_state["elapsedSeconds"] == str(5 * SHORT_STEP_SECONDS), control_state
        visit_archive = retain(control, archives, "control-visit", control_state)
        control_archives, _ = continue_planet(control, control_state, archives, "control", (), terminal)
        control_archives["visit"] = visit_archive
    results["control"] = control.metrics

    expected_visits = None
    expected_day = None
    writer_state = None
    writer_process = None
    reverse_sites = tuple(reversed(SITES))
    routes = (("forward", SITES), ("reverse", reverse_sites), ("restart", reverse_sites))
    for route, sites in routes:
        with observe(binary, directory / route, window=window, **required) as game:
            if route == "restart":
                assert game.metrics["instance"] != writer_process, (game.metrics, writer_process)
                state, timing = load(game, archives.slots["forward-mid-route"], writer_state)
                game.metrics["load"] = timing
                restored = retain(game, archives, "restart-loaded", state)
                compare("restart/loaded", control_archives["visit"], restored)
            else:
                state = start(game, **settings)
            if route == "forward":
                visits = visit_sites(game, state, sites[:1])
                midpoint = retain(game, archives, "forward-mid-route", state)
                compare("forward/mid-route", control_archives["visit"], midpoint)
                writer_state, writer_process = state, game.metrics["instance"]
                visits.update(visit_sites(game, state, sites[1:]))
            else:
                visits = visit_sites(game, state, sites)
            visit_archive = retain(game, archives, f"{route}-visit", state)
            compare(f"{route}/visit", control_archives["visit"], visit_archive)
            continuation, day_visits = continue_planet(game, state, archives, route, sites, terminal)
            for boundary, payload in continuation.items():
                compare(f"{route}/{boundary}", control_archives[boundary], payload)
            if route == "forward":
                expected_visits, expected_day = visits, day_visits
            else:
                match(f"{route}/deep-time", visits, expected_visits)
                match(f"{route}/day-time", day_visits, expected_day)
        results[route] = game.metrics
    points = [visit["fixedMatter"]["point"] for visit in expected_visits.values()]
    results["visitedChildren"] = child_coverage(control_state, points)
    return results


def main():
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    parser.add_argument("--revision", required=True, help="commit used to build the game binary")
    parser.add_argument("--seed", type=int, choices=(42, 43), action="append", help="repeat to select seeds")
    parser.add_argument("--volumes", type=int, choices=tuple(REFINEMENTS), action="append", help="repeat to select grids")
    parser.add_argument("--window", action="store_true", help="run the visiting processes in ordinary game windows")
    terminal_option(parser)
    options = parser.parse_args()
    if options.terminal_archive and (len(options.seed or ()) != 1 or len(options.volumes or ()) != 1):
        parser.error("Select the terminal archive's single --seed and --volumes configuration")
    binary = options.binary.resolve(strict=True)
    revision = subprocess.check_output(
        ["git", "rev-parse", "--verify", f"{options.revision}^{{commit}}"], cwd=ROOT, text=True
    ).strip()
    report = {"revision": revision, "gameSha256": digest(binary), "platform": platform.platform(), "window": options.window}
    output = ROOT / ".out" / "planet"
    output.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="voxel-visits-", dir=output))
    print(directory, flush=True)
    write_report(directory, "build.json", report)
    report.update(pairs={}, dayTime=bool(options.terminal_archive))
    with tempfile.TemporaryDirectory(prefix="profiles-", dir=directory) as home:
        for seed in dict.fromkeys(options.seed or (42, 43)):
            for volumes in dict.fromkeys(options.volumes or REFINEMENTS):
                label = f"{seed}-{volumes}"
                archives = Archives(Path(home) / label)
                result = verify_pair(binary, directory / label, seed, REFINEMENTS[volumes], archives, options.window, options.terminal_archive)
                report["pairs"][label] = result
                write_report(directory / label, "results.json", result)
                print(f"Verified visits for {seed}/{volumes}, child sites {result['visitedChildren']}", flush=True)
    write_report(directory, "results.json", report)


if __name__ == "__main__":
    main()
