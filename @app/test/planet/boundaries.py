"""Production request acknowledgements, completion and exact boundary identities."""

import time
from fractions import Fraction


# Deep Time seconds from docs/intervals.md. MCP transports N as a decimal string even above 2**53.
DEEP_TIME_SECONDS = 144_155_116_800_000_000
SHORT_STEP_SECONDS = 10
SHORT_STEP_COUNT = DEEP_TIME_SECONDS // SHORT_STEP_SECONDS
# Match QueryPlanet.cpp at each surface refinement. See docs/planet-adaptive-checks.md.
RUN_TIMEOUT_SECONDS = {0: 300, 1: 600, 2: 7200}


def configuration(seed=42, refinement=1, count=SHORT_STEP_COUNT, target=0, mixing_amplitude=None):
    request = {"seed": str(seed), "surfaceRefinements": refinement, "stepCount": str(count), "targetStep": str(target)}
    if mixing_amplitude is not None:
        request["mixingAmplitude"] = mixing_amplitude
    return request


def sample(state, *, day_seconds=None):
    assert state["worldAvailable"] is True, state
    step, count = int(state["step"]), int(state["stepCount"])
    assert 0 <= step <= count and count > 0, state
    elapsed = Fraction(step * DEEP_TIME_SECONDS, count)
    if day_seconds is not None:
        assert step == count
        elapsed += day_seconds
    expected = {
        # The S08 table in docs/seeded-checks.md specifies mixing version 1.
        "initializationVersion": 1,
        "timeMode": "deepTime" if day_seconds is None else "dayTime",
        "step": str(step),
        "stepCount": str(count),
        "elapsedSeconds": str(elapsed),
        "ageYears": str(elapsed / 31_557_600),
        "initialPointCount": 200 * 4 ** state["surfaceRefinements"],
    }
    if day_seconds is None:
        expected["revision"] = str(step + 1)
    for key, value in expected.items():
        assert state[key] == value, (key, state[key], value, state)
    assert state["pointCount"] >= state["initialPointCount"], state
    assert 0 <= state["mixingAmplitude"] <= 1, state
    if step == 0:
        assert state["pointCount"] == state["initialPointCount"], state
    fields = (*expected, "pointCount", "mixingAmplitude", "revision", "runIdentity", "seed", "surfaceRefinements")
    return {key: state[key] for key in fields}


def query_reply(game, state, *, day_seconds=None, **arguments):
    result = game.call("game_query", **arguments)
    assert sample(result, day_seconds=day_seconds) == sample(state, day_seconds=day_seconds), (state, result)
    assert result["view"] == state["view"] and result["targetStep"] == state["targetStep"], (state, result)
    return result


def query(game, state, **arguments):
    return query_reply(game, state, **arguments)["reading"]


def wait_for(game, accepted, phase="paused", *, timeout_seconds=240):
    deadline = time.monotonic() + timeout_seconds
    while True:
        state = game.call("game_get_state")
        assert state["runIdentity"] == accepted["runIdentity"], (accepted, state)
        assert state["phase"] != "failed", state
        if state["worldAvailable"] and state["phase"] == phase:
            return state
        if time.monotonic() >= deadline:
            raise TimeoutError((phase, state))
        time.sleep(0.02)


def complete(game, started, accepted, target):
    state = wait_for(game, accepted, timeout_seconds=RUN_TIMEOUT_SECONDS[accepted["surfaceRefinements"]])
    duration = time.monotonic() - started
    sample(state)
    assert state["step"] == state["targetStep"] == accepted["targetStep"] == str(target), state
    game.record(completionSeconds=duration, run=state["runIdentity"], target=target)
    return state


def begin(game, request):
    accepted = game.call("game_start_planet", **request)
    assert request.items() <= accepted.items(), accepted
    if accepted["worldAvailable"]:
        sample(accepted)
    else:
        unavailable = {
            "step",
            "revision",
            "elapsedSeconds",
            "ageYears",
            "initialPointCount",
            "pointCount",
            "reading",
            "presented",
            "initializationVersion",
        }
        assert unavailable.isdisjoint(accepted), accepted
    return accepted


def start(game, seed=42, refinement=1, count=SHORT_STEP_COUNT, target=0, *, mixing_amplitude=None):
    request = configuration(seed, refinement, count, target, mixing_amplitude)
    began = time.monotonic()
    accepted = begin(game, request)
    state = complete(game, began, accepted, target)
    assert request.items() <= state.items(), state
    label = f"{seed}-{state['initialPointCount']}-{count}-{target}"
    game.metrics[f"startSeconds-{label}"] = time.monotonic() - began
    return state


def origin(state):
    return {"runIdentity": state["runIdentity"], "revision": state["revision"]}


def advance(game, state, steps, *, replay=False):
    request = dict(origin(state), steps=steps)
    target = min(int(state["step"]) + steps, int(state["stepCount"]))
    began = time.monotonic()
    accepted = game.call("game_advance", **request)
    assert state["runIdentity"] == accepted["runIdentity"], (state, accepted)
    finished = complete(game, began, accepted, target)
    if replay:
        game.reject("game_advance", **request)
        assert sample(game.call("game_get_state")) == sample(finished)
    return finished


def day_time(game, state):
    entered = wait_for(game, game.call("game_enter_day_time"))
    sample(entered, day_seconds=0)
    assert entered["runIdentity"] == state["runIdentity"], entered
    began = time.monotonic()
    previous = entered
    for interval in range(1, 129):
        request = dict(origin(previous), numerator="1", denominator="128")
        accepted = game.call("game_advance_day_time", **request)
        current = wait_for(game, accepted)
        sample(current, day_seconds=Fraction(interval, 128))
        assert current["runIdentity"] == entered["runIdentity"], current
        assert int(current["revision"]) == int(previous["revision"]) + 1, current
        if interval == 1:
            game.reject("game_advance_day_time", **request)
        previous = current
    game.metrics["dayTimeSecondWallSeconds"] = time.monotonic() - began
