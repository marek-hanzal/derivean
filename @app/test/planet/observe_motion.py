"""Record private, headless S10 controls and plot their committed MCP readings on macOS."""

from argparse import ArgumentParser
import platform
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time

from boundaries import SHORT_STEP_COUNT, advance, complete, origin, query_reply, start
from planet_diagnostics import Diagnostic, TOOL, cursor, same_boundary
from plot_motion import plot
from readings import FIRST
from restart_archives import Archives
from restart_cases import distinct_process
from restart_storage import STORAGE_TOOLS, load
from session import observe, reconnect
from terminal_boundary import day_checkpoints, terminal_option
from verify import digest
from verify_restart import OUTPUT, ROOT, write_report
from voxel_archives import compare, retain


def read_boundary(game, diagnostic, state, previous, position):
    """The observer only reads. The caller owns advances, checkpoints and disconnections."""
    assert state["worldAvailable"] and state["phase"] == "paused", state
    began = time.monotonic()
    report = diagnostic.read(game, cursor(previous) if previous else None)
    diagnostic.check_instant(report, state)
    interval = report["lastInterval"]
    if interval["availability"] == "available":
        same_boundary(interval["end"], state)
    reply = query_reply(game, state, positionMeters=position)
    reading = reply["reading"]
    assert reading["positionMeters"] == position, reading
    duration = time.monotonic() - began
    game.record(observationSeconds=duration)
    return report, reading, duration


def itinerary(game, archives, name, settings, restored, reference):
    if restored is None:
        state = start(game, **settings)
    else:
        state, game.metrics["restore"] = load(game, archives.slots[f"single-{restored}"], reference[restored]["state"])
    yield state
    if name == "jump":
        began = time.monotonic()
        accepted = game.call("game_advance", **origin(state), steps=5)
        with reconnect(game) as (disconnected, connected):
            game.record(disconnectedSeconds=connected - disconnected)
            state = complete(game, began, accepted, 5)
            yield state
            yield advance(game, state, 1)
        return
    while int(state["step"]) < 6:
        state = advance(game, state, 1)
        yield state


def route(game, archives, settings, position, *, restored=None, reference=None):
    name = game.directory.name
    observed = name != "baseline"
    diagnostic = Diagnostic()
    observations = {}
    durations = []
    previous = None
    for state in itinerary(game, archives, name, settings, restored, reference):
        step = int(state["step"])
        label = f"{name}-{step}"
        observation = {"state": state}
        if observed:
            report, reading, duration = read_boundary(game, diagnostic, state, previous, position)
            durations.append(duration)
            continuity = report["continuity"]
            interval = report["lastInterval"]
            if previous is None:
                assert continuity["status"] == "untracked", report
                assert interval["reason"] == ("initialBoundary" if restored is None else "restoredBoundary"), interval
            elif name == "jump" and step == 5:
                assert continuity == {"status": "gap", "reason": "revisionsSkipped"}, report
                same_boundary(interval["start"], {**reference[4]["state"], "runIdentity": state["runIdentity"]})
            else:
                assert continuity["status"] == "adjacent", report
                same_boundary(interval["start"], previous)
            observation.update(instant=report["instant"], motion=interval.get("motion"), reading=reading)
        observation["physical"] = retain(game, archives, label, state)
        if reference is not None:
            expected = reference[step]
            compare(label, expected["physical"], observation["physical"])
            if "instant" in expected:
                for key in ("instant", "reading", "motion"):
                    if key == "motion" and previous is None:
                        continue  # Restoring retains no prior work.
                    assert observation[key] == expected[key], (label, key)
        observations[step] = observation
        previous = state
    if observed:
        game.metrics.update(diagnostics=diagnostic.timings(), observationMedianSeconds=statistics.median(durations),
                            observationTotalSeconds=sum(durations))
    return observations


def verify(binary, directory, settings, position, restored, terminal):
    archives = Archives(directory / "profile")
    metrics = {}

    def session(name):
        return observe(binary, directory / name, render=False, environment=archives.environment,
                       required_tools=(*STORAGE_TOOLS, TOOL))

    with session("baseline") as baseline:
        control = route(baseline, archives, settings, position)
        metrics["baseline"] = baseline.metrics
    with session("single") as single:
        reference = route(single, archives, settings, position, reference=control)
        metrics["single"] = single.metrics
    with session("restored") as reader:
        distinct_process(single, reader)
        route(reader, archives, settings, position, restored=restored, reference=reference)
        metrics["restored"] = reader.metrics
    with session("jump") as jump:
        route(jump, archives, settings, position, reference=reference)
        metrics["jump"] = jump.metrics
    with session("unmixed") as unmixed:
        route(unmixed, archives, {**settings, "mixing_amplitude": 0.0}, position)
        metrics["unmixed"] = unmixed.metrics
    if terminal:
        with session("terminal") as game:
            previous = start(game, **settings)
            day_checkpoints(game, archives, terminal, "terminal", previous, Diagnostic())
            metrics["terminal"] = game.metrics
    return metrics


def main():
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    parser.add_argument("--revision", required=True, help="source commit of the binary")
    parser.add_argument("--step-count", type=int, default=SHORT_STEP_COUNT, help="fixed Deep Time division N")
    parser.add_argument("--restore-step", type=int, choices=range(6), default=5)
    parser.add_argument("--position-meters", type=float, nargs=3, default=FIRST)
    terminal_option(parser)
    options = parser.parse_args()
    if not 6 <= options.step_count < 2**64:
        parser.error("The six-interval control requires an unsigned 64-bit step count of at least six")
    binary = options.binary.resolve(strict=True)
    revision = subprocess.check_output(
        ["git", "rev-parse", "--verify", f"{options.revision}^{{commit}}"], cwd=ROOT, text=True
    ).strip()
    settings = dict(seed=42, refinement=0, count=options.step_count, mixing_amplitude=0.01)
    report = dict(revision=revision, gameSha256=digest(binary), platform=platform.platform(), settings=settings,
                  positionMeters=options.position_meters, restoreStep=options.restore_step, timedPhysicalInputs=[])
    OUTPUT.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="observer-", dir=OUTPUT))
    print(directory, flush=True)
    write_report(directory, "build.json", report)
    report["metrics"] = verify(binary, directory, settings, options.position_meters, options.restore_step,
                               options.terminal_archive)
    write_report(directory, "results.json", report)
    print(plot(directory))


if __name__ == "__main__":
    main()
