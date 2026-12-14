"""Measure six 100 s production intervals, restart, replay and projections through local MCP."""

from argparse import ArgumentParser
import hashlib
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from boundaries import SHORT_STEP_COUNT, advance, complete, origin, sample, start
from diagnostic_archives import archived_points, close_inventory, inventory
from motion_diagnostics import check_displacement, check_maxima, check_peak_queries
from motion_material import check_trace, motion_difference, track_material
from motion_views import inspect_motion
from planet_diagnostics import TOOL, Diagnostic, cursor
from restart_archives import Archives
from restart_cases import distinct_process
from restart_storage import STORAGE_TOOLS, load
from restart_views import match
from session import observe
from verify import digest
from verify_planet_diagnostics import reconnect
from verify_restart import OUTPUT, REFINEMENTS, ROOT, write_report
from voxel_archives import compare, retain


def checkpoint(game, archives, name, state, diagnostic, expected=None, previous=None, *, views=False, initial=None):
    assert state["phase"] == "paused" and state["stepCount"] == str(SHORT_STEP_COUNT), state
    assert state["elapsedSeconds"] == str(100 * int(state["step"])), state
    payload = retain(game, archives, name, state)
    archive = archives.path(name).read_bytes()
    reference = inventory(archive)
    assert reference["pointCount"] == state["pointCount"], reference
    for field in ("massKilograms", "internalEnergyJoules"):
        close_inventory(name, field, state[field], reference[field])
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
    points = list(archived_points(archive))
    maxima = diagnostic.current["instant"]["inventory"]["motion"]
    check_maxima(maxima, points)
    if views:
        check_peak_queries(game, state, maxima, points)
        result["views"] = inspect_motion(game, state, name)
        for probe in ("near", "far", "inside"):
            check_trace(result["views"][probe], points)
        current = game.call("game_get_state")
        assert sample(current) == sample(state), current
        source = initial if initial else {"points": points, "views": result["views"]}
        result["material"] = track_material(game, current, points, source, interval=initial is not None and not expected)
        if expected:
            match(name, result["material"], expected["material"])
            match(name, result["views"], expected["views"])
        compare(f"{name} after views", payload, retain(game, archives, f"{name}-seen", state))
    game.record(checkpoint=name, archiveInventory=reference)
    write_report(game.directory, f"{name}.json", result)
    print(f"{name} at {state['elapsedSeconds']} s, revision {state['revision']}", flush=True)
    return {**result, "payload": payload, "state": state, "points": points}


def uninterrupted(game, archives, settings):
    diagnostic = Diagnostic()
    diagnostic.worldless(game)
    zero = start(game, **settings)
    diagnostic.boundary(game, zero)
    initial = checkpoint(game, archives, "jump-0", zero, diagnostic, views=True)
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
        middle = checkpoint(game, archives, "jump-5", five, diagnostic, views=True, initial=initial)
        six = advance(game, five, 1)
        diagnostic.boundary(game, six, five)
        final = checkpoint(game, archives, "jump-6", six, diagnostic, previous=middle["inventory"])
    game.metrics["diagnosticRoundTrips"] = diagnostic.timings()
    game.metrics["motion"] = motion_difference(initial, middle)
    return {0: initial, 5: middle, 6: final}


def restored(game, archives, expected):
    diagnostic = Diagnostic()
    diagnostic.worldless(game)
    source = expected[5]["state"]
    five, game.metrics["restore"] = load(game, archives.slots["jump-5"], source)
    diagnostic.restored(game, five, source)
    middle = checkpoint(game, archives, "load-5", five, diagnostic, expected[5], views=True, initial=expected[0])
    six = advance(game, five, 1)
    diagnostic.boundary(game, six, five)
    checkpoint(game, archives, "load-6", six, diagnostic, expected[6], middle["inventory"])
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
        references[step] = checkpoint(
            game, archives, f"single-{step}", state, diagnostic, expected.get(step),
            references[step - 1]["inventory"] if step else None,
        )
        if step:
            displacement = diagnostic.current["lastInterval"]["motion"]["maximumCornerDisplacement"]
            check_displacement(displacement, references[step - 1]["points"], references[step]["points"])
        if step == 5:
            # The jump reports only its last interval. Verify the start against the independently observed k4.
            start_boundary = {**previous, "runIdentity": expected[5]["sample"]["runIdentity"]}
            diagnostic.interval(expected[5]["diagnostic"], expected[5]["sample"], start_boundary)
        previous = state
    diagnostic.bad_cursors(game, state, references[0]["sample"], references[5]["sample"])
    game.metrics.update(singleRequestSeconds=durations, diagnosticRoundTrips=diagnostic.timings())


def verify(binary, directory, settings, review):
    archives = Archives(directory / "profile")
    options = dict(
        environment=archives.environment, review=review,
        required_tools=(*STORAGE_TOOLS, TOOL, "game_set_local_view", "game_query_local"),
    )
    with observe(binary, directory / "writer", **options) as writer:
        expected = uninterrupted(writer, archives, settings)
    with observe(binary, directory / "reader", **options) as reader:
        distinct_process(writer, reader)
        restored(reader, archives, expected)
        individual(reader, archives, settings, expected)
    return {"writer": writer.metrics, "reader": reader.metrics}


def main():
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    parser.add_argument("--revision", required=True, help="commit used to build the game binary")
    parser.add_argument("--volumes", type=int, choices=(200, 800), default=200)
    parser.add_argument("--seed", type=int, choices=(42, 43), default=42)
    parser.add_argument("--review", action="store_true", help="wait for PNG inspection before reading each startup state")
    options = parser.parse_args()
    binary = options.binary.resolve(strict=True)
    revision = subprocess.check_output(
        ["git", "rev-parse", "--verify", f"{options.revision}^{{commit}}"], cwd=ROOT, text=True
    ).strip()
    settings = dict(seed=options.seed, refinement=REFINEMENTS[options.volumes], count=SHORT_STEP_COUNT)
    report = {"revision": revision, "gameSha256": digest(binary), "platform": platform.platform(), "settings": settings}
    OUTPUT.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="motion-", dir=OUTPUT))
    print(directory, flush=True)
    write_report(directory, "build.json", report)
    report["metrics"] = verify(binary, directory, settings, options.review)
    write_report(directory, "results.json", report)
    print("Verified motion, projections, v2 restart and continuation", flush=True)


if __name__ == "__main__":
    main()
