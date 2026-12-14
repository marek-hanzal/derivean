"""Use an independent, complete Deep Time archive for the optional Day Time controls."""

from fractions import Fraction
from pathlib import Path
import time

from boundaries import origin, sample, wait_for
from diagnostic_archives import checkpoint, inventory
from restart_storage import boundary, operation
from voxel_archives import CLOCK, CLOCK_OFFSET, ENVELOPE, MATTER_HEADER, MAX_ARCHIVE_BYTES, METADATA
from voxel_archives import compare, material_tables, physical_bytes, retain


def terminal_option(parser):
    parser.add_argument("--terminal-archive", type=Path,
                        help="also check Day Time from a complete v2 Deep Time slot matching the selected seed and grid")


def terminal_count(mode, step, step_count):
    assert mode == 0 and step_count > 0 and step == step_count, (mode, step, step_count)
    return step_count


def enter_terminal(game, archives, source, label, previous):
    # The supplied v2 is a separate boundary condition. Its clock and matter remain untouched.
    with source.open("rb") as stream:
        archive = stream.read(MAX_ARCHIVE_BYTES + 1)
    assert len(archive) <= MAX_ARCHIVE_BYTES, source
    writer, seed, version, refinement, amplitude = METADATA.unpack_from(archive, ENVELOPE.size)
    physical = physical_bytes(archive, writer)
    assert (seed, version, refinement, amplitude) == (
        int(previous["seed"]), previous["initializationVersion"], previous["surfaceRefinements"], previous["mixingAmplitude"]
    ), (source, previous)
    count = terminal_count(*CLOCK.unpack_from(archive, CLOCK_OFFSET))
    slot = "terminal"
    archives.slots[slot] = "s10-terminal"
    destination = archives.path(slot)
    if not destination.exists():
        with destination.open("xb") as stream:
            stream.write(archive)
    assert destination.read_bytes() == archive, destination
    _, loaded, _ = operation(game, "load", archives.slots[slot])
    sample(loaded)
    assert loaded["phase"] == "paused" and loaded["step"] == loaded["targetStep"] == loaded["stepCount"] == str(count), loaded
    assert loaded["storage"]["boundary"] == loaded["origin"] == {**boundary(loaded), "runIdentity": str(writer)}, loaded
    assert loaded["runIdentity"] not in (str(writer), previous["runIdentity"]), loaded
    assert loaded["timeMode"] == "deepTime" and loaded["ageYears"] == "4568000000", loaded
    compare(label, physical, retain(game, archives, label + "-terminal", loaded))
    game.record(dayTimeSource=str(source), terminalRun=loaded["runIdentity"], terminalStepCount=str(count),
                historyVerified=False)
    return loaded


def enter_day(game, state):
    entered = wait_for(game, game.call("game_enter_day_time"))
    sample(entered, day_seconds=0)
    assert entered["runIdentity"] == state["runIdentity"] and entered["ageYears"] == state["ageYears"], entered
    return entered


def day_steps(game, state, start_interval, final_interval):
    for interval in range(start_interval + 1, final_interval + 1):
        accepted = game.call("game_advance_day_time", **origin(state), numerator="1", denominator="128")
        next_state = wait_for(game, accepted)
        sample(next_state, day_seconds=Fraction(interval, 128))
        assert next_state["runIdentity"] == state["runIdentity"], next_state
        assert int(next_state["revision"]) == int(state["revision"]) + 1, next_state
        state = next_state
    return state


def material_payload(archive):
    offset = material_tables(archive)["pointOffset"] - MATTER_HEADER.size
    return physical_bytes(archive, METADATA.unpack_from(archive, ENVELOPE.size)[0])[offset:]


def day_checkpoints(game, archives, source, route, state, diagnostic):
    previous = enter_terminal(game, archives, source, route, state)
    archive = archives.path(route + "-terminal").read_bytes()
    previous_inventory = inventory(archive)
    if diagnostic:
        diagnostic.restored(game, previous, state)
        diagnostic.inventory("terminal", previous_inventory)
    states, checkpoints, durations = {}, {}, []
    for interval in range(3):
        name = f"day-{interval}"
        began = time.monotonic()
        state = enter_day(game, previous) if interval == 0 else day_steps(game, previous, interval - 1, interval)
        if diagnostic:
            diagnostic.boundary(game, state, previous)
        durations.append(time.monotonic() - began)
        states[name] = state
        reference = checkpoint(game, archives, route, name, state, checkpoints)
        if interval == 0:
            assert state["revision"] == previous["revision"], state
            entry = archives.path(f"{route}-{name}").read_bytes()
            compare("Day Time entry matter", material_payload(archive), material_payload(entry))
        if diagnostic:
            diagnostic.inventory(name, reference, previous_inventory)
        previous, previous_inventory = state, reference
    game.metrics["dayBoundarySeconds"] = durations
    game.metrics["dayTimeSource"] = {"path": str(source), "stepCount": state["stepCount"], "historyVerified": False}
    return states, checkpoints
