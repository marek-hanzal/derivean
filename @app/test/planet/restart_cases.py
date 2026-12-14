"""Exercise restart and continuation on each seed and resolution independently."""

import time
from fractions import Fraction

from boundaries import SHORT_STEP_COUNT, SHORT_STEP_SECONDS, advance, configuration, day_time, origin, sample, start, wait_for
from planet_interfaces import detail_position, interface_positions, read_interface
from readings import FIRST
from restart_archives import REJECTIONS
from restart_storage import POLL_SECONDS, STORAGE_TOOLS, boundary, load, operation, save
from restart_views import inspect, location_readings, match
from session import observe
from terminal_boundary import enter_terminal
from voxel_archives import compare, read_saved, retain

DAY_SAVE_INTERVAL = 37
DAY_END_INTERVAL = 38
DAY_SAVE_SECONDS = Fraction(DAY_SAVE_INTERVAL, 128)


def check_deep_time(state, step):
    sample(state)
    assert state["elapsedSeconds"] == str(step * SHORT_STEP_SECONDS) and state["step"] == state["targetStep"] == str(step), state
    assert state["phase"] == "paused", state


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


def fail_load(game, slot, before, diagnostic=None):
    expected_readings = location_readings(game, before)
    _, afterward, _ = operation(game, "load", slot, expected_phase="failed")
    error = afterward["storage"]["error"].strip()
    assert error and (diagnostic is None or diagnostic in error.lower()), (slot, error, diagnostic)
    assert boundary(afterward) == boundary(before), afterward
    assert afterward["phase"] == before["phase"] and afterward["view"] == before["view"], afterward
    match(slot, location_readings(game, afterward), expected_readings)


def switch_running(game, seed, source, slot):
    # The longest horizon keeps the old world in flight without artificial worker controls.
    maximum = 2**64 - 1
    other_refinement = 1 if source["surfaceRefinements"] == 0 else 0
    other = game.call("game_start_planet", **configuration(85 - seed, other_refinement, maximum, maximum - 1))
    running = wait_for(game, other, "running")
    assert running["seed"] == str(85 - seed) and running["initialPointCount"] != source["initialPointCount"], running
    selected = game.call("game_set_view", positionMeters=FIRST, inspectorVisible=True)
    previous_frame, _, _ = game.capture("superseded-run")
    assert selected["phase"] == previous_frame["phase"] == "running", (selected, previous_frame)
    assert previous_frame["runIdentity"] == running["runIdentity"], previous_frame
    loaded, timing = load(game, slot, source)
    assert loaded["runIdentity"] != running["runIdentity"], (running, loaded)
    game.reject("game_advance", **origin(running), steps=1)
    game.record(switchedInitialVolumes=[running["initialPointCount"], loaded["initialPointCount"]])
    return loaded, timing


def distinct_process(writer, reader):
    # observe() waits for the writer to exit cleanly and for its socket to be removed.
    assert writer.metrics["instance"] != reader.metrics["instance"], (writer.metrics, reader.metrics)
    assert writer.metrics["processIdentifier"] != reader.metrics["processIdentifier"], (writer.metrics, reader.metrics)
    assert writer.metrics["peakResidentBytes"] > 0, writer.metrics


def deep_step(game, state, step):
    state = advance(game, state, step - int(state["step"]))
    check_deep_time(state, step)
    return state


def uninterrupted(binary, directory, archives, session_options, settings, terminal):
    with observe(binary, directory, render=False, **session_options) as continuous:
        zero = start(continuous, **settings)
        check_deep_time(zero, 0)
        expected = {"zero": retain(continuous, archives, "continuous-zero", zero)}
        five = deep_step(continuous, zero, 5)
        expected["five"] = retain(continuous, archives, "continuous-five", five)
        six = deep_step(continuous, five, 6)
        expected["six"] = retain(continuous, archives, "continuous-six", six)
        if terminal:
            final = enter_terminal(continuous, archives, terminal, "continuous", six)
            expected["final"] = retain(continuous, archives, "continuous-final", final)
            day = day_steps(continuous, enter_day(continuous, final), 0, DAY_SAVE_INTERVAL)
            expected["day"] = retain(continuous, archives, "continuous-day", day)
            later = day_steps(continuous, day, DAY_SAVE_INTERVAL, DAY_END_INTERVAL)
            expected["next-day"] = retain(continuous, archives, "continuous-next-day", later)
    return expected, continuous.metrics


def verify_pair(binary, directory, seed, refinement, archives, *, terminal=None, negative_cases=False, switch_grids=False):
    directory.mkdir()
    slots = archives.slots
    session_options = dict(required_tools=STORAGE_TOOLS, environment=archives.environment)
    settings = dict(seed=seed, refinement=refinement, count=SHORT_STEP_COUNT)
    expected, continuous_metrics = uninterrupted(binary, directory / "continuous", archives, session_options, settings, terminal)
    split = archives.path("continuous-five").read_bytes()
    geometry = interface_positions(split, 200 * 4 ** refinement)
    stages = {"continuous": continuous_metrics}
    checkpoints = {}
    timings = {}

    def record_save(game, name, state):
        timing = save(game, slots[name], state)
        timings[f"save-{name}"] = timing
        compare(f"writer/{name}", expected[name], read_saved(game, archives.path(name), name, state, timing))

    with observe(binary, directory / "writer", **session_options) as writer:
        zero = start(writer, **settings)
        check_deep_time(zero, 0)
        checkpoints["zero"] = inspect(writer, zero, "step-0")
        record_save(writer, "zero", zero)
        five = deep_step(writer, zero, 5)
        near = detail_position(split, five)
        checkpoints["interface"] = read_interface(writer, five, geometry)
        checkpoints["five"] = inspect(writer, five, "step-5", near=near)
        if five["pointCount"] > five["initialPointCount"]:
            assert checkpoints["five"]["readings"]["near"]["point"] >= five["initialPointCount"], checkpoints["five"]
        record_save(writer, "five", five)
        if terminal:
            final = enter_terminal(writer, archives, terminal, "writer", five)
            checkpoints["final"] = inspect(writer, final, "terminal")
            record_save(writer, "final", final)
            day = day_steps(writer, enter_day(writer, final), 0, DAY_SAVE_INTERVAL)
            checkpoints["day"] = inspect(writer, day, "day", day_seconds=DAY_SAVE_SECONDS)
            record_save(writer, "day", day)
    stages["writer"] = writer.metrics
    if negative_cases:
        archives.damage()

    def compare_readback(game, key, checkpoint, label, *, day_seconds=None, position=near):
        actual = inspect(game, checkpoint, label, day_seconds=day_seconds, near=position, reverse=True)
        match(f"restored {key}", actual, checkpoints[key])
        compare(f"restored/{key}", expected[key], retain(game, archives, f"restored-{key}", checkpoint))

    with observe(binary, directory / "reader", **session_options) as reader:
        distinct_process(writer, reader)
        restored, timings["load-five"] = load(reader, slots["five"], five)
        assert not restored["inspectorVisible"], restored
        compare_readback(reader, "five", restored, "step-5")
        current = reader.call("game_get_state")
        match("restored interface", read_interface(reader, current, geometry), checkpoints["interface"])
        if negative_cases:
            stable = reader.call("game_get_state")
            for name, diagnostic in REJECTIONS.items():
                fail_load(reader, slots[name], stable, diagnostic)
            compare("after rejected loads", expected["five"], retain(reader, archives, "after-rejections", stable))
        six = deep_step(reader, restored, 6)
        assert six["origin"] == boundary(five), six
        compare("after a resumed step", expected["six"], retain(reader, archives, "restored-six", six))

        restored, timings["load-zero"] = load(reader, slots["zero"], zero)
        compare_readback(reader, "zero", restored, "step-0", position=FIRST)
        first = advance(reader, restored, 1)
        five_from_zero = deep_step(reader, first, 5)
        assert first["origin"] == five_from_zero["origin"] == boundary(zero), five_from_zero
        compare("refinement after restored year zero", expected["five"], retain(reader, archives, "five-from-zero", five_from_zero))

        if switch_grids:
            switched, timings["load-running"] = switch_running(reader, seed, five, slots["five"])
            compare("grid switch", expected["five"], retain(reader, archives, "switched", switched))
        if terminal:
            restored, timings["load-final"] = load(reader, slots["final"], final)
            compare_readback(reader, "final", restored, "terminal", position=FIRST)
            entered = enter_day(reader, restored)
            assert entered["origin"] == boundary(final), entered
            restored, timings["load-day"] = load(reader, slots["day"], day, DAY_SAVE_SECONDS)
            compare_readback(reader, "day", restored, "day", day_seconds=DAY_SAVE_SECONDS, position=FIRST)
            later = day_steps(reader, restored, DAY_SAVE_INTERVAL, DAY_END_INTERVAL)
            assert later["origin"] == boundary(day), later
            compare("after a resumed Day Time interval", expected["next-day"], retain(reader, archives, "restored-next-day", later))
            restored, _ = load(reader, slots["final"], final)
            day_time(reader, restored)
    stages["reader"] = reader.metrics
    return {
        "seed": seed,
        "initialVolumes": zero["initialPointCount"],
        "volumesAtFive": five["pointCount"],
        "stages": stages,
        "timings": timings,
        "archiveBytes": archives.sizes(("zero", "five", "final", "day") if terminal else ("zero", "five")),
        "checkpoints": checkpoints,
    }


def compare_save_cost(binary, directory, archives, seed, refinement):
    session_options = dict(required_tools=STORAGE_TOOLS, environment=archives.environment)
    results = {}
    for name in ("withSave", "withoutSave"):
        with observe(binary, directory / name, **session_options) as game:
            five = start(game, seed=seed, refinement=refinement, count=SHORT_STEP_COUNT, target=5)
            initial = inspect(game, five, "before")
            if name == "withSave":
                results[name] = save(game, archives.slots["five"], five)
            else:
                baseline = []
                for observation in results["withSave"]["stateRoundTrips"]:
                    began = time.monotonic()
                    assert boundary(game.call("game_get_state")) == boundary(five)
                    baseline.append({"seconds": time.monotonic() - began})
                    if observation["phase"] == "pending":
                        time.sleep(POLL_SECONDS)
                results[name] = {"stateRoundTrips": baseline}
            match(name, inspect(game, five, "after"), initial)
            results[name]["nextAdvanceSeconds"] = timed_advance(game, five)
        results[name]["metrics"] = game.metrics
    results["archiveBytes"] = archives.sizes(("five",))["five"]
    assert results["archiveBytes"] == results["withSave"]["byteCount"], results
    return results


def timed_advance(game, five):
    began = time.monotonic()
    advance(game, five, 1)
    return time.monotonic() - began
