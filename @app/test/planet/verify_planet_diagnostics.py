"""Exercise the production planet diagnostics MCP tool in private headless macOS games."""

from argparse import ArgumentParser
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

from boundaries import SHORT_STEP_COUNT, SHORT_STEP_SECONDS, advance, origin, sample, start, wait_for
from diagnostic_archives import checkpoint, inventory
from planet_diagnostics import TOOL, Diagnostic, cursor
from restart_archives import Archives
from restart_cases import day_steps, enter_day
from restart_storage import STORAGE_TOOLS, load
from session import observe, reconnect
from terminal_boundary import enter_terminal, terminal_option
from verify import digest
from verify_restart import ROOT, write_report
from views import capture
from voxel_archives import compare

LAST_STEP = 6


def controlled(binary, directory, archives, route, terminal, diagnostic=None):
    required = (*STORAGE_TOOLS, TOOL) if diagnostic else STORAGE_TOOLS
    with observe(binary, directory, required_tools=required, environment=archives.environment) as game:
        if diagnostic:
            diagnostic.worldless(game)
        previous = None
        checkpoints = {}
        states = {}
        deep_durations = []
        previous_inventory = None
        for step in range(LAST_STEP + 1):
            name = f"deep-{step}"
            began = time.monotonic()
            state = start(game, refinement=0, count=SHORT_STEP_COUNT) if previous is None else advance(game, previous, 1)
            assert int(state["step"]) == step, state
            command_duration = time.monotonic() - began
            if step in (0, 5):
                capture(game, state, name)
                assert state["initialPointCount"] == 200 and state["elapsedSeconds"] == str(step * SHORT_STEP_SECONDS), state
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
            diagnostic.bad_cursors(game, state, states["deep-0"], states["deep-5"])

        day_durations = []
        if terminal:
            previous = enter_terminal(game, archives, terminal, route, state)
            previous_inventory = inventory(terminal.read_bytes())
            if diagnostic:
                diagnostic.restored(game, previous, state)
                diagnostic.inventory("terminal", previous_inventory)
        for interval in range(3 if terminal else 0):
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
        previous = start(game, seed=43, refinement=0)
        routes = [("deep-5", "deep-6", None)]
        if "day-1" in states:
            routes.append(("day-1", "day-2", Fraction(1, 128)))
        for saved, continued, day_seconds in routes:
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
        replacement = start(game, seed=43, refinement=0)
        diagnostic.replaced(game, replacement, successor)
        game.reject("game_advance", **origin(successor), steps=1)
        assert sample(game.call("game_get_state")) == sample(replacement)
        game.metrics["diagnosticRoundTrips"] = diagnostic.timings()
    return game.metrics


def slow_reader(binary, directory, archives, checkpoints, states, diagnostic, control_steps, terminal):
    hold_seconds = max(1, 1.5 * control_steps[0])
    assert hold_seconds + 0.1 < 8, ("Control workload leaves insufficient time to measure backpressure", hold_seconds)
    # Require the first read well before the full measured remap step could fit after disconnection.
    first_read_limit = control_steps[0] / 4
    with observe(binary, directory, required_tools=(*STORAGE_TOOLS, TOOL), environment=archives.environment) as game:
        zero = start(game, refinement=0, count=SHORT_STEP_COUNT)
        diagnostic.boundary(game, zero)
        connection = game.client.connection
        connection.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, 4096)
        accepted = game.call("game_advance", **origin(zero), steps=LAST_STEP)
        assert accepted["runIdentity"] == zero["runIdentity"] and accepted["targetStep"] == str(LAST_STEP), accepted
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
            assert int(final["step"]) > buffered_step, ("No progress under backpressure", final)
            final = wait_for(game, accepted)
            assert final["step"] == str(LAST_STEP), final
            interval_start = {**states["deep-5"], "runIdentity": zero["runIdentity"]}
            diagnostic.gap(game, final, cursor(zero), "revisionsSkipped", interval_start)
            actual = {}
            reference = checkpoint(game, archives, "slow", "deep-6", final, actual)
            diagnostic.inventory("deep-6", reference)
            compare("slow client, Deep Time k6", checkpoints["deep-6"], actual["deep-6"])
            if not terminal:
                game.metrics["diagnosticRoundTrips"] = diagnostic.timings()
                return game.metrics
            loaded = enter_terminal(game, archives, terminal, "slow", final)
            diagnostic.restored(game, loaded, final)
            entered = enter_day(game, loaded)
            diagnostic.boundary(game, entered, loaded)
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
    parser.add_argument("--baseline-only", action="store_true", help="capture the matching route without diagnostics")
    parser.add_argument("--baseline", type=Path, help="compare v2 checkpoints with a prior baseline-only results.json")
    terminal_option(parser)
    options = parser.parse_args()
    binary = options.binary.resolve(strict=True)
    revision = subprocess.check_output(
        ["git", "rev-parse", "--verify", f"{options.revision}^{{commit}}"], cwd=ROOT, text=True
    ).strip()
    report = {"revision": revision, "gameSha256": digest(binary), "platform": platform.platform()}
    report["dayTime"] = bool(options.terminal_archive)
    output = ROOT / ".out" / "planet-diagnostics"
    output.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="mcp-", dir=output))
    print(directory, flush=True)
    with tempfile.TemporaryDirectory(prefix="profiles-", dir=directory) as home:
        profiles = Path(home)
        terminal = options.terminal_archive
        control, _, metrics = controlled(binary, directory / "control", Archives(profiles / "control"), "control", terminal)
        report["physicalArchiveSha256"] = {name: hashlib.sha256(value).hexdigest() for name, value in control.items()}
        report["metrics"] = {"control": metrics}
        if options.baseline:
            expected = json.loads(options.baseline.read_text())["physicalArchiveSha256"]
            assert report["physicalArchiveSha256"] == expected, (report["physicalArchiveSha256"], expected)
        if not options.baseline_only:
            diagnostic = Diagnostic()
            archives = Archives(profiles / "observed")
            observed, states, metrics = controlled(binary, directory / "observed", archives, "observed", terminal, diagnostic)
            assert observed.keys() == control.keys()
            for name in observed:
                compare(name, control[name], observed[name])
            report["metrics"]["observed"] = metrics
            report["metrics"]["restored"] = restored(
                binary, directory / "restored", archives, control, states, diagnostic
            )
            control_steps = report["metrics"]["control"]["deepBoundarySeconds"][1:]
            report["metrics"]["slowReader"] = slow_reader(
                binary, directory / "slow", Archives(profiles / "slow"), control, states, diagnostic, control_steps, terminal
            )
    write_report(directory, "results.json", report)
    print("Verified v2 checkpoints and continued state", flush=True)


if __name__ == "__main__":
    main()
