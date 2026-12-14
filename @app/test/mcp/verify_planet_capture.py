"""Check the submitted inspector across selections, revisions and Day Time."""

from fractions import Fraction
from pathlib import Path

from mcp_client import connected, discover, game_process
from verify_local_terrain import verify_local_frame
from verify_neighborhoods import verify_inspector_neighborhoods
from verify_planet_control import IDENTITY, MAXIMUM, START, boundary, paused, pipeline, start_planet
from verify_section import verify_orientation, verify_section


def verify_captures(binary):
    with game_process(binary) as (_, endpoint), connected(endpoint) as client:
        discover(client)
        start = start_planet(client, {**START, "seed": MAXIMUM, "stepCount": 1})
        run = start["runIdentity"]
        state = paused(client, run, 0)
        assert state["seed"] == MAXIMUM
        verify_section(client)
        client.call("game_set_view", {"screen": [0.5, 0.5], "section": True, "layer": "pressure",
                                      "inspectorVisible": True})
        image = client.call("game_screenshot")
        pixels = Path(image["path"]).read_bytes()
        assert pixels.startswith(b"\x89PNG") and image["viewport"]["width"] > 0
        assert image["scale"]["unit"] == "Pa" and image["view"]["section"]
        assert all(image[key] == state[key] for key in IDENTITY)
        assert image["initializationVersion"] == state["initializationVersion"]
        verify_inspector_neighborhoods(client, image)
        client.call("game_set_view", {"positionMeters": [0, 0, 20_000_000], "section": False})
        client.call("game_advance", {**boundary(state), "steps": MAXIMUM})
        end = paused(client, run, 1)
        assert end["ageYears"] == "4568000000" and end["view"] != image["view"]
        assert not client.call("game_query")["reading"]["occupied"]
        presented = client.call("game_get_state")["presented"]
        assert all(image[key] == value for key, value in presented.items())
        assert presented["reading"] == image["reading"] and presented["step"] == "0"
        assert Path(image["path"]).read_bytes() == pixels
        client.call("game_enter_day_time")
        day = paused(client, run, 1, "dayTime")
        assert day["elapsedSeconds"] == end["elapsedSeconds"]
        interval = {**boundary(day), "numerator": "1", "denominator": 128}
        for change in ({"numerator": 0}, {"denominator": 0}, {"runIdentity": MAXIMUM}):
            client.call("game_advance_day_time", {**interval, **change}, expect_error=True)
        pipeline(client, "game_advance_day_time", interval)
        advanced = paused(client, run, 1, "dayTime")
        client.call("game_advance_day_time", interval, expect_error=True)
        assert Fraction(advanced["elapsedSeconds"]) - Fraction(day["elapsedSeconds"]) == Fraction(1, 128)
        assert advanced["presented"] == presented
        new_image = client.call("game_screenshot")
        assert Path(new_image["path"]).read_bytes().startswith(b"\x89PNG")
        assert all(new_image[key] == advanced[key] for key in IDENTITY)
        assert new_image["initializationVersion"] == advanced["initializationVersion"] == image["initializationVersion"]
        assert not new_image["reading"]["occupied"]
        verify_inspector_neighborhoods(client, new_image)
        assert all(reading["occupiedCubicMeters"] == 0 for reading in new_image["neighborhoods"])
        restarted = start_planet(client, {**START, "seed": 42, "surfaceRefinements": 1, "targetStep": 5})
        assert restarted["runIdentity"] != run
        paused(client, restarted["runIdentity"], 5)
        verify_orientation(client)
        verify_local_frame(client)
    print("Captured sample survives new queries, selection, time and Day Time requests until another submission")
