"""Exercise restart and continuation on each seed and resolution independently."""

import time
from fractions import Fraction

from boundaries import advance, configuration, origin, sample, start, wait_for
from readings import FIRST
from restart_storage import POLL_SECONDS, STORAGE_TOOLS, boundary, load, operation, save
from restart_views import inspect, location_readings, match
from session import observe

STEP_COUNT = 16
IMAGES_AT = (5, 10, 11)
AGES = {0: "0", 5: "1427500000", 10: "2855000000", 11: "3140500000", 16: "4568000000"}
DAY_SAVE_INTERVAL = 37
DAY_END_INTERVAL = 128


def check_deep_time(state, step):
    sample(state)
    assert state["ageYears"] == AGES[step] and state["step"] == state["targetStep"] == str(step), state
    assert state["phase"] == "paused", state


def main_steps(game, state, first_step):
    checkpoints = {}
    for step in (value for value in IMAGES_AT if value >= first_step):
        if int(state["step"]) < step:
            state = advance(game, state, step - int(state["step"]))
        check_deep_time(state, step)
        checkpoints[str(step)] = inspect(game, state, f"step-{step}")
    return state, checkpoints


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
    assert error and (diagnostic is None or diagnostic in error.lower()), afterward
    assert boundary(afterward) == boundary(before), afterward
    assert afterward["phase"] == before["phase"] and afterward["view"] == before["view"], afterward
    match(slot, location_readings(game, afterward), expected_readings)


def switch_running(game, seed, source, slot):
    # The longest horizon keeps the old world in flight without artificial worker controls.
    maximum = 2**64 - 1
    other_refinement = 1 if source["surfaceRefinements"] == 0 else 0
    other = game.call("game_start_planet", **configuration(85 - seed, other_refinement, maximum, maximum - 1))
    running = wait_for(game, other, "running")
    assert running["seed"] == str(85 - seed) and running["pointCount"] != source["pointCount"], running
    selected = game.call("game_set_view", positionMeters=FIRST, inspectorVisible=True)
    previous_frame, _, _ = game.capture("superseded-run")
    assert selected["phase"] == previous_frame["phase"] == "running", (selected, previous_frame)
    assert previous_frame["runIdentity"] == running["runIdentity"], previous_frame
    loaded, timing = load(game, slot, source)
    assert loaded["runIdentity"] != running["runIdentity"], (running, loaded)
    game.reject("game_advance", **origin(running), steps=1)
    game.record(switchedVolumes=[running["pointCount"], loaded["pointCount"]])
    return loaded, timing


def distinct_process(writer, reader):
    # observe() waits for the writer to exit cleanly and for its socket to be removed.
    assert writer.metrics["instance"] != reader.metrics["instance"], (writer.metrics, reader.metrics)
    assert writer.metrics["processIdentifier"] != reader.metrics["processIdentifier"], (writer.metrics, reader.metrics)
    assert writer.metrics["peakResidentBytes"] > 0, writer.metrics


def verify_pair(binary, directory, seed, refinement, archives, *, negative_cases=False, switch_grids=False):
    directory.mkdir()
    slots = archives.slots
    session_options = dict(required_tools=STORAGE_TOOLS, environment=archives.environment)
    stages = {}
    timings = {}
    with observe(binary, directory / "continuous", **session_options) as continuous:
        zero = start(continuous, seed=seed, refinement=refinement, count=STEP_COUNT)
        check_deep_time(zero, 0)
        zero_reference = location_readings(continuous, zero)
        state, checkpoints = main_steps(continuous, zero, 10)
        final = advance(continuous, state, STEP_COUNT - 11)
        check_deep_time(final, STEP_COUNT)
        final_reference = location_readings(continuous, final)
        if switch_grids:
            final_projection = inspect(continuous, final, "reference-step-16")
        entered = enter_day(continuous, final)
        day_entry_reference = location_readings(continuous, entered, Fraction(0))
        day = day_steps(continuous, entered, 0, DAY_SAVE_INTERVAL)
        day_reference = location_readings(continuous, day, Fraction(DAY_SAVE_INTERVAL, 128))
        day_end = day_steps(continuous, day, DAY_SAVE_INTERVAL, DAY_END_INTERVAL)
        day_end_reference = location_readings(continuous, day_end, Fraction(1))
    stages["continuous"] = continuous.metrics

    with observe(binary, directory / "save-at-five", **session_options) as writer:
        zero = start(writer, seed=seed, refinement=refinement, count=STEP_COUNT)
        match("before saving step 0", location_readings(writer, zero), zero_reference)
        timings["saveZero"] = save(writer, slots["zero"], zero)
        five = advance(writer, zero, 5)
        check_deep_time(five, 5)
        checkpoints["5"] = inspect(writer, five, "step-5")
        timings["saveFive"] = save(writer, slots["five"], five)
    stages["writer"] = writer.metrics
    if negative_cases:
        archives.damage()

    with observe(binary, directory / "restart-at-five", **session_options) as resumed:
        distinct_process(writer, resumed)
        restored, timings["loadFive"] = load(resumed, slots["five"], five)
        if negative_cases:
            # Missing and malformed archives must leave the usable, previously loaded world intact.
            fail_load(resumed, slots["missing"], restored)
            fail_load(resumed, slots["truncated"], restored, "length")
            fail_load(resumed, slots["damaged"], restored, "checksum")
        state, resumed_checkpoints = main_steps(resumed, restored, 5)
        match("continued after step 5", resumed_checkpoints, checkpoints)
        assert state["origin"] == boundary(five), state
        final = advance(resumed, state, STEP_COUNT - 11)
        check_deep_time(final, STEP_COUNT)
        match("before saving the Deep Time horizon", location_readings(resumed, final), final_reference)
        timings["saveFinal"] = save(resumed, slots["final"], final)
        day = day_steps(resumed, enter_day(resumed, final), 0, DAY_SAVE_INTERVAL)
        match("before saving Day Time", location_readings(resumed, day, Fraction(DAY_SAVE_INTERVAL, 128)), day_reference)
        timings["saveDay"] = save(resumed, slots["day"], day)
    stages["resumed"] = resumed.metrics

    with observe(binary, directory / "restart-boundaries", **session_options) as boundaries:
        distinct_process(resumed, boundaries)
        restored, timings["loadZero"] = load(boundaries, slots["zero"], zero)
        match("after loading step 0", location_readings(boundaries, restored), zero_reference)
        first_step = advance(boundaries, restored, 1)
        assert first_step["origin"] == boundary(zero), first_step
        five_from_zero = advance(boundaries, first_step, 4)
        assert five_from_zero["origin"] == boundary(zero), five_from_zero
        five_reference = {key: checkpoints["5"][key] for key in ("sample", "readings")}
        match("step 5 from restored step 0", location_readings(boundaries, five_from_zero), five_reference)
        if switch_grids:
            restored, timings["loadFinal"] = switch_running(boundaries, seed, final, slots["final"])
            match("after switching grids", inspect(boundaries, restored, "replacement-step-16"), final_projection)
        else:
            restored, timings["loadFinal"] = load(boundaries, slots["final"], final)
            match("after loading the Deep Time horizon", location_readings(boundaries, restored), final_reference)
        entered = enter_day(boundaries, restored)
        assert entered["origin"] == boundary(final), entered
        match("on entering Day Time after a load", location_readings(boundaries, entered, Fraction(0)), day_entry_reference)
        restored, timings["loadDay"] = load(boundaries, slots["day"], day, Fraction(DAY_SAVE_INTERVAL, 128))
        match("after loading Day Time", location_readings(boundaries, restored, Fraction(DAY_SAVE_INTERVAL, 128)), day_reference)
        day_end = day_steps(boundaries, restored, DAY_SAVE_INTERVAL, DAY_END_INTERVAL)
        assert day_end["origin"] == boundary(day), day_end
        match("after the exact Day Time second", location_readings(boundaries, day_end, Fraction(1)), day_end_reference)
    stages["boundaries"] = boundaries.metrics
    archive_bytes = archives.sizes(("zero", "five", "final", "day"))
    for checkpoint, suffix in (("zero", "Zero"), ("five", "Five"), ("final", "Final"), ("day", "Day")):
        assert timings[f"save{suffix}"]["byteCount"] == archive_bytes[checkpoint], (checkpoint, timings, archive_bytes)
    return {
        "seed": seed,
        "volumes": 200 * 4**refinement,
        "stages": stages,
        "timings": timings,
        "archiveBytes": archive_bytes,
        "checkpoints": checkpoints,
    }


def compare_save_cost(binary, directory, archives):
    session_options = dict(required_tools=STORAGE_TOOLS, environment=archives.environment)
    results = {}
    for name in ("withSave", "withoutSave"):
        with observe(binary, directory / name, **session_options) as game:
            five = start(game, count=STEP_COUNT, target=5)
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
    advance(game, five, 5)
    return time.monotonic() - began
