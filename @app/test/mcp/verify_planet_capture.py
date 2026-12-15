"""Check the submitted inspector across selections and committed steps."""

from pathlib import Path

from mcp_client import connected, discover, game_process
from verify_local_terrain import verify_local_frame
from verify_neighborhoods import vacuum_position, verify_inspector_neighborhoods
from verify_planet_control import IDENTITY, MAXIMUM, START, boundary, paused, start_planet
from verify_section import verify_orientation, verify_section
from verify_surface_flight import verify_surface_flight


LAYERS = {"iron", "temperature", "pressure", "density", "liquid", "gravity", "speed"}


def verify_captures(binary):
    with game_process(binary) as (_, endpoint), connected(endpoint) as client:
        schemas = discover(client)
        assert LAYERS == set(schemas["game_set_view"]["properties"]["layer"]["enum"])
        start = start_planet(client, {**START, "seed": MAXIMUM})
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
        initial_report = client.call("game_get_planet_diagnostics")
        assert initial_report["worldAvailable"] and initial_report["lastInterval"]["availability"] == "unavailable"
        outside = vacuum_position(image["reading"])
        client.call("game_set_view", {"positionMeters": outside, "section": False})
        client.call("game_advance", {**boundary(state), "steps": 1})
        advanced = paused(client, run, 1)
        assert advanced["elapsedSeconds"] == "10" and advanced["view"] != image["view"], advanced
        vacuum = client.call("game_query")["reading"]
        assert not vacuum["occupied"] and vacuum["depthMeters"] is None
        presented = client.call("game_get_state")["presented"]
        assert all(image[key] == value for key, value in presented.items())
        assert presented["reading"] == image["reading"] and presented["step"] == "0"
        assert Path(image["path"]).read_bytes() == pixels
        new_image = client.call("game_screenshot")
        assert Path(new_image["path"]).read_bytes().startswith(b"\x89PNG")
        assert all(new_image[key] == advanced[key] for key in IDENTITY)
        assert new_image["initializationVersion"] == advanced["initializationVersion"] == image["initializationVersion"]
        assert new_image["reading"]["positionMeters"] == outside and not new_image["reading"]["occupied"]
        verify_inspector_neighborhoods(client, new_image)
        assert all(reading["occupiedCubicMeters"] == 0 for reading in new_image["neighborhoods"])
        report = client.call("game_get_planet_diagnostics", {"previous": initial_report["cursor"]})
        assert report["continuity"] == {"status": "adjacent"}, report
        assert report["lastInterval"]["availability"] == "available", report
        # Check the unsigned jump cap on acceptance, then cancel the unfinished run.
        capped = client.call("game_advance", {**boundary(advanced), "steps": MAXIMUM})
        assert capped["targetStep"] == advanced["stepCount"] and capped["phase"] == "running", capped
        client.call("game_pause")
        restarted = start_planet(client, {**START, "seed": 42, "surfaceRefinements": 1, "targetStep": 1})
        assert restarted["runIdentity"] != run
        paused(client, restarted["runIdentity"], 1)
        verify_orientation(client)
        verify_local_frame(client)
        verify_surface_flight(client)
    print("Captured sample survives new queries, selection and steps until another submission")
