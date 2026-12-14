"""Use an independent, complete Deep Time archive for the optional Day Time controls."""

from pathlib import Path

from boundaries import SHORT_STEP_COUNT, sample
from restart_storage import operation
from voxel_archives import CLOCK, CLOCK_OFFSET, ENVELOPE, MAX_ARCHIVE_BYTES, METADATA, compare, physical_bytes, retain


def terminal_option(parser):
    parser.add_argument("--terminal-archive", type=Path,
                        help="also check Day Time from a complete v2 Deep Time slot matching the selected seed and grid")


def enter_terminal(game, archives, source, label, previous):
    # The caller provides a complete native save. Never construct or advance its clock in the harness.
    with source.open("rb") as stream:
        archive = stream.read(MAX_ARCHIVE_BYTES + 1)
    assert len(archive) <= MAX_ARCHIVE_BYTES, source
    writer, seed, version, refinement, amplitude = METADATA.unpack_from(archive, ENVELOPE.size)
    physical = physical_bytes(archive, writer)
    assert (seed, version, refinement, amplitude) == (
        int(previous["seed"]), previous["initializationVersion"], previous["surfaceRefinements"], previous["mixingAmplitude"]
    ), (source, previous)
    assert CLOCK.unpack_from(archive, CLOCK_OFFSET) == (0, SHORT_STEP_COUNT, SHORT_STEP_COUNT), source
    slot = "terminal"
    archives.slots[slot] = "s10-terminal"
    destination = archives.path(slot)
    if not destination.exists():
        with destination.open("xb") as stream:
            stream.write(archive)
    assert destination.read_bytes() == archive, destination
    _, loaded, _ = operation(game, "load", archives.slots[slot])
    sample(loaded)
    assert loaded["phase"] == "paused" and loaded["step"] == loaded["targetStep"] == loaded["stepCount"], loaded
    assert loaded["origin"]["runIdentity"] == str(writer) and loaded["runIdentity"] != str(writer), loaded
    assert loaded["timeMode"] == "deepTime" and loaded["ageYears"] == "4568000000", loaded
    compare(label, physical, retain(game, archives, label + "-terminal", loaded))
    game.record(dayTimeSource=str(source), terminalRun=loaded["runIdentity"])
    return loaded
