"""No-display control, live pause, supersession, zero seed and independent resolutions."""

import math
import time

from boundaries import (
    advance,
    begin,
    configuration,
    day_time,
    origin,
    sample,
    start,
    wait_for,
)
from readings import FIRST, SECOND, probes, site
from views import capture, edit


def no_display(game, expected):
    state = start(game, target=5)
    assert "presented" not in state and not state["inspectorVisible"], state
    assert probes(game, state) == expected
    state = advance(game, state, 1)
    assert probes(game, state) == expected
    assert "presented" not in state, state


def running(game):
    maximum = 2**64 - 1
    # Keep a resting control while the clock may cross different committed revisions between socket replies.
    request = configuration(seed=maximum, refinement=0, count=maximum, target=maximum - 1, mixing_amplitude=0)
    accepted = begin(game, request)
    before = wait_for(game, accepted, "running")
    assert request.items() <= before.items(), before
    sample(before)
    game.reject("game_advance", **origin(before), steps=1)
    turned = game.call("game_set_view", inspectorVisible=True, longitudeRadians=0.9, positionMeters=FIRST)
    assert turned["phase"] == "running" and turned["inspectorVisible"], turned
    frame, _, _ = game.capture("running")
    current = game.call("game_get_state")
    assert sample(current["presented"]) == sample(frame), current
    assert current["presented"]["reading"] == frame["reading"], current
    result = game.call("game_query")
    paused = wait_for(game, game.call("game_pause"))
    # Calls are sequential. The next state may be newer than the retained frame.
    for observation in (frame, result, paused):
        sample(observation)
        assert observation["runIdentity"] == before["runIdentity"], observation
        assert observation["targetStep"] == request["targetStep"], observation
    assert frame["phase"] == result["phase"] == "running"
    assert int(before["step"]) <= int(frame["step"]) <= int(result["step"]) <= int(paused["step"])
    assert frame["reading"] == result["reading"] == site(game, paused)
    selected = edit(game, paused, positionMeters=SECOND)
    assert capture(game, selected, "paused")[0]["reading"] == site(game, selected, SECOND)
    resumed = game.call("game_resume")
    assert resumed["targetStep"] == paused["targetStep"], resumed
    deadline = time.monotonic() + 10
    while time.monotonic() < deadline:
        later = game.call("game_get_state")
        assert later["phase"] == "running" and later["runIdentity"] == paused["runIdentity"]
        if int(later["step"]) > int(paused["step"]):
            sample(later)
            return later
        time.sleep(0.01)
    raise TimeoutError("Resume did not advance beyond the paused boundary")


def restart(game, initial):
    unfinished = running(game)
    state = start(game, refinement=0)
    assert state["runIdentity"] != unfinished["runIdentity"], state
    game.reject("game_advance", **origin(unfinished), steps=1)
    coarse = site(game, state)
    assert coarse["depthMeters"] != initial["depthMeters"], (coarse, initial)
    state = advance(game, state, 5)
    after = site(game, state)
    # For seed 42 on this grid, A is outside the two partitioned supports.
    for key in (
        "point", "cornersMeters", "components", "temperatureKelvin", "pressurePascals", "ironMassPercent",
        "liquidMassPercent", "volumeCubicMeters", "massKilograms", "internalEnergyJoules",
    ):
        assert after[key] == coarse[key], (key, after[key], coarse[key])
    # The same occupied geometry and point field can round differently after regrouping mass sources.
    position_tolerance = 64 * math.ulp(coarse["referenceRadiusMeters"])
    for key in ("depthMeters", "referenceRadiusMeters", "signedHeightMeters"):
        assert abs(after[key] - coarse[key]) <= position_tolerance, (key, after[key], coarse[key], position_tolerance)
    assert math.dist(after["centerOfMassMeters"], coarse["centerOfMassMeters"]) <= position_tolerance, (after, coarse)
    gravity_tolerance = 64 * math.ulp(coarse["gravityMetersPerSecondSquared"])
    assert math.dist(after["accelerationMetersPerSecondSquared"], coarse["accelerationMetersPerSecondSquared"]) <= (
        gravity_tolerance
    ), (after, coarse, gravity_tolerance)
    potential_tolerance = 64 * math.ulp(coarse["potentialJoulesPerKilogram"])
    assert abs(after["potentialJoulesPerKilogram"] - coarse["potentialJoulesPerKilogram"]) <= potential_tolerance, (
        after, coarse, potential_tolerance
    )
    capture(game, state, "42-5-coarse")
    state = advance(game, state, 5)
    # Once the partition is fixed, the whole reading, including the estimated owner mean, repeats exactly.
    assert site(game, state) == after, after
    day_time(game, state)


def resolution(game, refined):
    zero = start(game, seed=0)
    # docs/seeded-checks.md reports Fe mass fraction at the buried point 307.
    reading = site(game, zero, [1_947_391.275, 649_130.425, 278_198.754])
    assert abs(reading["ironMassPercent"] / 100 - 0.300205381) <= 5.01e-10, reading
    game.reject("game_start_planet", **configuration(count=0))
    game.reject("game_run_to", targetStep=9)
    assert sample(game.call("game_get_state")) == sample(zero)
    state = start(game, refinement=0, count=16, target=5)
    assert state["ageYears"] == "1427500000", state
    site(game, state)
    if refined:
        state = start(game, refinement=2, target=5)
        reading = site(game, state)
        # docs/seeded-display.md, site A at 3200 volumes, seed 42. Half a final digit plus conversion roundoff.
        assert abs(reading["depthMeters"] - 2_399_006.789) <= 0.000501, reading
        assert abs(reading["ironMassPercent"] - 29.983704) <= 0.000000501
        capture(game, state, "42-5-refined")
