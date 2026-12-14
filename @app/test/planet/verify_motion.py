"""Measure six production intervals, restart, replay and projections through local MCP."""

from argparse import ArgumentParser
import hashlib
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from archive_projection import check_initial, check_projection
from boundaries import DEEP_TIME_SECONDS, SHORT_STEP_SECONDS, advance, complete, origin, sample, start
from diagnostic_archives import archived_points, checkpoint
from motion_balance import check_owner_balances
from motion_diagnostics import check_maxima, check_movement, check_peak_queries
from motion_material import check_selection, check_trace, motion_difference, track_material
from motion_views import inspect_motion
from planet_diagnostics import TOOL, Diagnostic, cursor
from readings import probes
from restart_archives import Archives
from restart_cases import distinct_process
from restart_storage import STORAGE_TOOLS, load
from restart_views import match
from session import observe, reconnect
from terminal_boundary import day_checkpoints, terminal_option
from verify import digest
from verify_restart import OUTPUT, REFINEMENTS, ROOT, write_report
from voxel_archives import compare, retain


def motion_checkpoint(game, archives, name, state, diagnostic, expected=None, previous=None, *, views=False, initial=None):
    assert state["phase"] == "paused" and state["stepCount"] == game.metrics["stepCount"], state
    assert int(state["elapsedSeconds"]) * int(state["stepCount"]) == int(state["step"]) * DEEP_TIME_SECONDS, state
    saved = {}
    reference = checkpoint(game, archives, None, name, state, saved)
    payload = saved[name]
    diagnostic.inventory(name, reference, previous)
    result = {
        "sample": sample(state), "inventory": reference, "diagnostic": diagnostic.current,
        "physicalArchiveSha256": hashlib.sha256(payload).hexdigest(),
    }
    if expected:
        compare(name, expected["payload"], payload)
        assert result["diagnostic"]["instant"] == expected["diagnostic"]["instant"], name
        if result["diagnostic"]["lastInterval"]["availability"] == "available":
            assert result["diagnostic"]["lastInterval"]["motion"] == expected["diagnostic"]["lastInterval"]["motion"], name
    points = list(archived_points(archives.path(name).read_bytes()))
    if state["step"] == "0":
        check_initial(points, state["surfaceRefinements"])
    maxima = diagnostic.current["instant"]["inventory"]["motion"]
    check_maxima(maxima, points)
    if views:
        work = {}
        interval = diagnostic.current["lastInterval"]
        check_peak_queries(game, state, maxima, points, interval, work)
        if initial and not expected:
            result["trackedSelection"] = check_selection(game, state, initial, points)
        result["views"] = inspect_motion(game, state, name, interval, work)
        readings = {name: result["views"][name] for name in ("near", "far", "inside")}
        for reading in readings.values():
            check_trace(reading, points)
        geometry = check_projection(points, readings)
        assert geometry["inside"]["surfacePoint"] == readings["inside"]["point"], geometry
        result["geometry"] = geometry
        current = game.call("game_get_state")
        assert sample(current) == sample(state), current
        source = initial if initial else {"points": points, "views": result["views"]}
        result["material"] = track_material(game, current, points, source, interval, work)
        result["ownerWork"] = work
        if expected:
            match(name, result["material"], expected["material"])
            match(name, result["views"], expected["views"])
        compare(f"{name} after views", payload, retain(game, archives, f"{name}-seen", state))
    write_report(game.directory, f"{name}.json", result)
    print(f"{name} at {state['elapsedSeconds']} s, revision {state['revision']}", flush=True)
    return {**result, "payload": payload, "state": state, "points": points}


def initial_checkpoint(game, archives, settings):
    diagnostic = Diagnostic()
    diagnostic.worldless(game)
    zero = start(game, **settings)
    diagnostic.boundary(game, zero)
    initial = motion_checkpoint(game, archives, "jump-0", zero, diagnostic, views=True)
    return diagnostic, zero, initial


def uninterrupted(game, archives, settings):
    diagnostic, zero, initial = initial_checkpoint(game, archives, settings)
    began = time.monotonic()
    accepted = game.call("game_advance", **origin(zero), steps=5)
    assert accepted["runIdentity"] == zero["runIdentity"], accepted
    # The game owns the accepted target even when the requesting client disconnects.
    with reconnect(game) as (disconnected, connected):
        game.record(clientDisconnectedSeconds=connected - disconnected)
        five = complete(game, began, accepted, 5)
        game.metrics["jumpSeconds"] = time.monotonic() - began
        result = diagnostic.read(game, cursor(zero))
        diagnostic.check_instant(result, five)
        assert result["continuity"] == {"status": "gap", "reason": "revisionsSkipped"}, result
        middle = motion_checkpoint(game, archives, "jump-5", five, diagnostic, views=True, initial=initial)
        six = advance(game, five, 1)
        diagnostic.boundary(game, six, five)
        final = motion_checkpoint(game, archives, "jump-6", six, diagnostic, previous=middle["inventory"])
    game.metrics["diagnosticRoundTrips"] = diagnostic.timings()
    game.metrics["motion"] = motion_difference(initial, middle)
    return {0: initial, 5: middle, 6: final}


def restored(game, archives, expected):
    diagnostic = Diagnostic()
    diagnostic.worldless(game)
    source = expected[5]["state"]
    five, game.metrics["restore"] = load(game, archives.slots["jump-5"], source)
    diagnostic.restored(game, five, source)
    middle = motion_checkpoint(game, archives, "load-5", five, diagnostic, expected[5], views=True, initial=expected[0])
    six = advance(game, five, 1)
    diagnostic.boundary(game, six, five)
    motion_checkpoint(game, archives, "load-6", six, diagnostic, expected[6], middle["inventory"])
    game.metrics["restoreDiagnosticRoundTrips"] = diagnostic.timings()


def individual(game, archives, settings, expected):
    diagnostic = Diagnostic()
    previous = None
    references = {}
    durations = []
    for step in range(7):
        began = time.monotonic()
        state = start(game, **settings) if step == 0 else advance(game, previous, 1)
        durations.append(time.monotonic() - began)
        assert state["step"] == str(step), state
        diagnostic.boundary(game, state, previous)
        references[step] = motion_checkpoint(
            game, archives, f"single-{step}", state, diagnostic, expected.get(step),
            references[step - 1]["inventory"] if step else None,
        )
        if step:
            check_movement(diagnostic.current["lastInterval"]["motion"], references[step - 1]["points"], references[step]["points"])
        if step == 5:
            # The jump reports only its last interval. Verify the start against the independently observed k4.
            start_boundary = {**previous, "runIdentity": expected[5]["sample"]["runIdentity"]}
            diagnostic.interval(expected[5]["diagnostic"], expected[5]["sample"], start_boundary)
            game.metrics["ownerWork"] = check_owner_balances(
                expected[5]["ownerWork"], expected[5]["diagnostic"]["lastInterval"], references[4]["points"], references[5]["points"]
            )
        previous = state
    diagnostic.bad_cursors(game, state, references[0]["sample"], references[5]["sample"])
    game.metrics.update(singleRequestSeconds=durations, diagnosticRoundTrips=diagnostic.timings())


def first_interval(game, archives, settings):
    diagnostic, zero, initial = initial_checkpoint(game, archives, settings)
    state = game.call("game_get_state")
    assert probes(game, state) == [initial["views"][field] for field in ("near", "far")]
    following = advance(game, zero, 1)
    diagnostic.boundary(game, following, zero)
    later = motion_checkpoint(game, archives, "jump-1", following, diagnostic, previous=initial["inventory"],
                              views=True, initial=initial)
    state = game.call("game_get_state")
    assert probes(game, state) == [later["views"][field] for field in ("near", "far")]
    interval = diagnostic.current["lastInterval"]
    check_movement(interval["motion"], initial["points"], later["points"])
    game.metrics["ownerWork"] = check_owner_balances(later["ownerWork"], interval, initial["points"], later["points"])
    game.metrics["motion"] = motion_difference(initial, later)
    game.metrics["diagnosticRoundTrips"] = diagnostic.timings()


def verify(binary, directory, settings, review, *, first_only=False, terminal=None):
    archives = Archives(directory / "profile")
    options = dict(
        environment=archives.environment, review=review,
        required_tools=(*STORAGE_TOOLS, TOOL, "game_set_local_view", "game_query_local"),
    )
    with observe(binary, directory / "writer", **options) as writer:
        writer.metrics["stepCount"] = str(settings["count"])
        if first_only:
            first_interval(writer, archives, settings)
            if terminal:
                day_checkpoints(writer, archives, terminal, "motion", writer.call("game_get_state"), Diagnostic())
            return {"writer": writer.metrics}
        expected = uninterrupted(writer, archives, settings)
    with observe(binary, directory / "reader", **options) as reader:
        reader.metrics["stepCount"] = str(settings["count"])
        distinct_process(writer, reader)
        restored(reader, archives, expected)
        individual(reader, archives, settings, expected)
        if terminal:
            day_checkpoints(reader, archives, terminal, "motion", reader.call("game_get_state"), Diagnostic())
    return {"writer": writer.metrics, "reader": reader.metrics}


def main():
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    parser.add_argument("--revision", required=True, help="commit used to build the game binary")
    parser.add_argument("--volumes", type=int, choices=(200, 800), default=200)
    parser.add_argument("--seed", type=int, choices=(42, 43), default=42)
    parser.add_argument("--step-seconds", type=int, choices=(10, 100), default=SHORT_STEP_SECONDS)
    parser.add_argument("--first-interval", action="store_true", help="measure only k0 and k1, without a restart")
    parser.add_argument("--review", action="store_true", help="wait for PNG inspection before reading each startup state")
    terminal_option(parser)
    options = parser.parse_args()
    binary = options.binary.resolve(strict=True)
    revision = subprocess.check_output(
        ["git", "rev-parse", "--verify", f"{options.revision}^{{commit}}"], cwd=ROOT, text=True
    ).strip()
    settings = dict(seed=options.seed, refinement=REFINEMENTS[options.volumes], count=DEEP_TIME_SECONDS // options.step_seconds)
    report = {"revision": revision, "gameSha256": digest(binary), "platform": platform.platform(), "settings": settings}
    report["scope"] = "firstInterval" if options.first_interval else "restartAndContinuation"
    report["dayTime"] = bool(options.terminal_archive)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="motion-", dir=OUTPUT))
    print(directory, flush=True)
    write_report(directory, "build.json", report)
    report["metrics"] = verify(binary, directory, settings, options.review, first_only=options.first_interval,
                               terminal=options.terminal_archive)
    write_report(directory, "results.json", report)
    if options.first_interval:
        print("Verified initial state and first interval projections", flush=True)
    else:
        print("Verified motion, projections, v2 restart and continuation", flush=True)


if __name__ == "__main__":
    main()
