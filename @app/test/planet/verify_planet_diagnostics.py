"""Exercise the production planet diagnostics MCP tool in private headless macOS games."""

from argparse import ArgumentParser
from contextlib import contextmanager
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import platform
import socket
import subprocess
import sys
import tempfile
import time

from boundaries import advance, origin, sample, start, wait_for
from diagnostic_archives import close_inventory, inventory
from planet_diagnostics import TOOL, Diagnostic, cursor
from restart_archives import Archives
from restart_cases import day_steps, enter_day
from restart_storage import STORAGE_TOOLS, load
from session import connected, discover, observe
from verify import digest
from verify_restart import ROOT, write_report
from views import capture
from voxel_archives import compare, retain

STEP_COUNT = 16


def checkpoint(game, archives, route, name, state, checkpoints):
    slot = f"{route}-{name}"
    checkpoints[name] = retain(game, archives, slot, state)
    reference = inventory(archives.path(slot).read_bytes())
    for field in ("elapsedSeconds", "pointCount"):
        assert state[field] == reference[field], (name, field, state[field], reference[field])
    for field in ("massKilograms", "internalEnergyJoules"):
        close_inventory(name, field, state[field], reference[field])
    game.record(checkpoint=name, archiveInventory=reference)
    return reference


def controlled(binary, directory, archives, route, diagnostic=None):
    required = (*STORAGE_TOOLS, TOOL) if diagnostic else STORAGE_TOOLS
    with observe(binary, directory, required_tools=required, environment=archives.environment) as game:
        if diagnostic:
            diagnostic.worldless(game)
        previous = None
        checkpoints = {}
        states = {}
        deep_durations = []
        previous_inventory = None
        for step in range(STEP_COUNT + 1):
            name = f"deep-{step}"
            began = time.monotonic()
            state = start(game, count=STEP_COUNT) if previous is None else advance(game, previous, 1)
            assert int(state["step"]) == step, state
            command_duration = time.monotonic() - began
            if step in (0, 5):
                capture(game, state, name)
                assert (state["initialPointCount"], state["pointCount"]) == (800, 800 if step == 0 else 802), state
            began = time.monotonic()
            if diagnostic:
                diagnostic.boundary(game, state, previous)
            deep_durations.append(command_duration + (time.monotonic() - began))
            states[name] = state
            reference = checkpoint(game, archives, route, name, state, checkpoints)
            if diagnostic:
                diagnostic.inventory(name, reference, previous_inventory)
            previous, previous_inventory = state, reference

        if diagnostic:
            diagnostic.bad_cursors(game, state, states["deep-0"], states["deep-15"])

        day_durations = []
        for interval in range(3):
            name = f"day-{interval}"
            began = time.monotonic()
            state = enter_day(game, previous) if interval == 0 else day_steps(game, previous, interval - 1, interval)
            if diagnostic:
                diagnostic.boundary(game, state, previous)
            day_durations.append(time.monotonic() - began)
            states[name] = state
            reference = checkpoint(game, archives, route, name, state, checkpoints)
            if diagnostic:
                diagnostic.inventory(name, reference, previous_inventory)
            previous, previous_inventory = state, reference
        game.metrics.update(deepBoundarySeconds=deep_durations, dayBoundarySeconds=day_durations)
        if diagnostic:
            game.metrics["diagnosticRoundTrips"] = diagnostic.timings()
    return checkpoints, states, game.metrics


def restored(binary, directory, archives, checkpoints, states, diagnostic):
    with observe(binary, directory, required_tools=(*STORAGE_TOOLS, TOOL), environment=archives.environment) as game:
        diagnostic.worldless(game)
        previous = start(game, seed=43, count=STEP_COUNT)
        for saved, continued, day_seconds in (("deep-5", "deep-6", None), ("day-1", "day-2", Fraction(1, 128))):
            state, _ = load(game, archives.slots[f"observed-{saved}"], states[saved], day_seconds)
            diagnostic.restored(game, state, previous)
            actual = {}
            saved_inventory = checkpoint(game, archives, "restored", saved, state, actual)
            diagnostic.inventory(saved, saved_inventory)
            compare(f"restored {saved}", checkpoints[saved], actual[saved])

            successor = advance(game, state, 1) if day_seconds is None else day_steps(game, state, 1, 2)
            diagnostic.boundary(game, successor, state)
            reference = checkpoint(game, archives, "restored", continued, successor, actual)
            diagnostic.inventory(continued, reference, saved_inventory)
            compare(f"continued {continued}", checkpoints[continued], actual[continued])
            previous = successor
        replacement = start(game, seed=43, count=STEP_COUNT)
        diagnostic.replaced(game, replacement, successor)
        game.reject("game_advance", **origin(successor), steps=1)
        assert sample(game.call("game_get_state")) == sample(replacement)
        game.metrics["diagnosticRoundTrips"] = diagnostic.timings()
    return game.metrics


@contextmanager
def reconnect(game):
    game.client.close()
    disconnected_at = time.monotonic()
    # Leave the endpoint unconnected long enough for the native loop to observe EOF.
    time.sleep(0.05)
    with connected(game.endpoint) as client:
        reconnected_at = time.monotonic()
        assert TOOL in discover(client)
        game.client = client
        game.last_reply = time.monotonic()
        yield disconnected_at, reconnected_at


def slow_reader(binary, directory, archives, checkpoints, states, diagnostic, control_steps):
    hold_seconds = max(1, 1.5 * sum(control_steps))
    assert hold_seconds + 0.1 < 8, ("Control workload leaves insufficient time to measure backpressure", hold_seconds)
    # Require the first read well before the full measured remap step could fit after disconnection.
    first_read_limit = control_steps[0] / 4
    with observe(binary, directory, required_tools=(*STORAGE_TOOLS, TOOL), environment=archives.environment) as game:
        zero = start(game, count=STEP_COUNT)
        diagnostic.boundary(game, zero)
        connection = game.client.connection
        connection.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, 4096)
        accepted = game.call("game_advance", **origin(zero), steps=STEP_COUNT)
        assert accepted["runIdentity"] == zero["runIdentity"] and accepted["targetStep"] == str(STEP_COUNT), accepted
        unread_since = game.last_reply
        queued_requests = 32
        for _ in range(queued_requests):
            game.client.identifier += 1
            game.client.send({"id": game.client.identifier, "method": "tools/call",
                              "params": {"name": TOOL, "arguments": {"previous": cursor(zero)}}})
        # Leave the single client's response queue unread across the initial refinement.
        time.sleep(0.1)
        buffered = connection.recv(1024 * 1024, socket.MSG_PEEK)
        time.sleep(hold_seconds)
        unread = connection.recv(1024 * 1024, socket.MSG_PEEK)
        replies = unread.split(b"\n")[:-1]
        assert buffered == unread and 0 < len(replies) < queued_requests, ("Expected steady backpressure", len(replies))
        last_buffered = json.loads(replies[-1])["result"]["structuredContent"]
        assert last_buffered["cursor"]["runIdentity"] == zero["runIdentity"], last_buffered
        buffered_step = int(last_buffered["instant"]["step"])
        assert buffered_step == 0, ("The socket queue must fill before the first physical step", last_buffered)
        with reconnect(game) as (disconnected_at, reconnected_at):
            final = game.call("game_get_state")
            unread_seconds = disconnected_at - unread_since
            disconnect_to_first_read = game.last_reply - disconnected_at
            game.record(queuedDiagnosticRequests=queued_requests, unreadBytes=len(unread),
                        bufferedCompleteReplies=len(replies), unreadSeconds=unread_seconds,
                        reconnectToFirstReadSeconds=game.last_reply - reconnected_at,
                        disconnectToFirstReadSeconds=disconnect_to_first_read, disconnectToFirstReadLimitSeconds=first_read_limit,
                        lastBufferedStep=buffered_step, firstStepAfterReconnect=int(final["step"]))
            assert unread_seconds < 8 and game.last_reply - unread_since < 10, (
                "Backpressure observation exceeded its deadline", unread_seconds, game.last_reply - unread_since)
            assert disconnect_to_first_read < first_read_limit, ("Late first read", disconnect_to_first_read, first_read_limit)
            assert final["phase"] == "paused" and final["step"] == str(STEP_COUNT), ("Jump incomplete at first read", final)
            interval_start = {**states["deep-15"], "runIdentity": zero["runIdentity"]}
            diagnostic.gap(game, final, cursor(zero), "revisionsSkipped", interval_start)
            actual = {}
            reference = checkpoint(game, archives, "slow", "deep-16", final, actual)
            diagnostic.inventory("deep-16", reference)
            compare("slow client, final Deep Time", checkpoints["deep-16"], actual["deep-16"])
            entered = enter_day(game, final)
            diagnostic.boundary(game, entered, final)
            accepted = game.call("game_advance_day_time", **origin(entered), numerator="1", denominator="128")
            assert accepted["runIdentity"] == entered["runIdentity"], accepted

        with reconnect(game):
            day = wait_for(game, accepted)
            sample(day, day_seconds=Fraction(1, 128))
            diagnostic.boundary(game, day, entered)
            reference = checkpoint(game, archives, "slow", "day-1", day, actual)
            diagnostic.inventory("day-1", reference)
            compare("reconnect, Day Time", checkpoints["day-1"], actual["day-1"])
            successor = day_steps(game, day, 1, 2)
            diagnostic.boundary(game, successor, day)
            later = checkpoint(game, archives, "slow", "day-2", successor, actual)
            diagnostic.inventory("day-2", later, reference)
            compare("continued after disconnect", checkpoints["day-2"], actual["day-2"])
        game.metrics["diagnosticRoundTrips"] = diagnostic.timings()
    return game.metrics


def main():
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    parser.add_argument("--revision", required=True, help="commit used to build the game binary")
    parser.add_argument("--baseline-only", action="store_true", help="capture the matching route on a pre-diagnostics build")
    parser.add_argument("--baseline", type=Path, help="compare v2 checkpoints with a prior baseline-only results.json")
    options = parser.parse_args()
    binary = options.binary.resolve(strict=True)
    revision = subprocess.check_output(
        ["git", "rev-parse", "--verify", f"{options.revision}^{{commit}}"], cwd=ROOT, text=True
    ).strip()
    report = {"revision": revision, "gameSha256": digest(binary), "platform": platform.platform()}
    output = ROOT / ".out" / "planet-diagnostics"
    output.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="mcp-", dir=output))
    print(directory, flush=True)
    with tempfile.TemporaryDirectory(prefix="profiles-", dir=directory) as home:
        profiles = Path(home)
        control, _, metrics = controlled(binary, directory / "control", Archives(profiles / "control"), "control")
        report["physicalArchiveSha256"] = {name: hashlib.sha256(value).hexdigest() for name, value in control.items()}
        report["metrics"] = {"control": metrics}
        if options.baseline:
            expected = json.loads(options.baseline.read_text())["physicalArchiveSha256"]
            assert report["physicalArchiveSha256"] == expected, (report["physicalArchiveSha256"], expected)
        if not options.baseline_only:
            diagnostic = Diagnostic()
            archives = Archives(profiles / "observed")
            observed, states, metrics = controlled(binary, directory / "observed", archives, "observed", diagnostic)
            assert observed.keys() == control.keys()
            for name in observed:
                compare(name, control[name], observed[name])
            report["metrics"]["observed"] = metrics
            report["metrics"]["restored"] = restored(
                binary, directory / "restored", archives, control, states, diagnostic
            )
            control_steps = report["metrics"]["control"]["deepBoundarySeconds"][1:]
            report["metrics"]["slowReader"] = slow_reader(
                binary, directory / "slow", Archives(profiles / "slow"), control, states, diagnostic, control_steps
            )
    write_report(directory, "results.json", report)
    print("Verified v2 checkpoints and continued state", flush=True)


if __name__ == "__main__":
    main()
