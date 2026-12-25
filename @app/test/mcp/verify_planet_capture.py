"""Check presented orbital globe captures, layers, flat map, selections, steps and disabled storage."""

from pathlib import Path

from mcp_client import connected, discover, game_process
from verify_planet_control import IDENTITY, MAXIMUM, START, boundary, paused, start_planet, vacuum_position


LAYERS = {
    "natural",
    "elevation",
    "waterDepth",
    "seaIce",
    "precipitation",
    "aridity",
    "sedimentCover",
    "volcanicEdifices",
    "glacialErosion",
    "soilThickness",
    "vegetationBiomass",
    "biogenicCarbonate",
    "temperature",
    "heatFlux",
    "mantleFlow",
    "crustalMotion",
    "crustalStrain",
    "plasticDamage",
    "thermalLithosphere",
    "lowerCrustBasalt",
    "upperCrustFelsic",
    "cratonicKeel",
    "slabPull",
    "iron",
    "pressure",
    "density",
    "liquid",
    "gravity",
}

VECTOR_OVERLAYS = {
    "none",
    "mantleVelocity",
    "plateVelocity",
    "slabPull",
    "ridgePush",
}


def verify_captures(binary):
    with game_process(binary) as (_, endpoint), connected(endpoint) as client:
        schemas = discover(client)
        assert LAYERS == set(schemas["game_set_view"]["properties"]["layer"]["enum"])
        assert VECTOR_OVERLAYS == set(schemas["game_set_view"]["properties"]["vectorOverlay"]["enum"])
        start = start_planet(client, {**START, "seed": MAXIMUM})
        run = start["runIdentity"]
        state = paused(client, run, 0)
        assert state["seed"] == MAXIMUM

        # Orbital view with pressure layer and inspector
        client.call("game_set_view", {"screen": [0.5, 0.5], "layer": "pressure", "inspectorVisible": True})
        image = client.call("game_screenshot")
        pixels = Path(image["path"]).read_bytes()
        assert pixels.startswith(b"\x89PNG") and image["viewport"]["width"] > 0
        assert image["view"]["layer"] == "pressure" and not image["view"]["flatMap"]
        assert all(image[key] == state[key] for key in IDENTITY)
        assert image["initializationVersion"] == state["initializationVersion"]

        # 2:1 flat map with Voronoi grid capture
        client.call("game_set_view", {"flatMap": True, "showGrid": True, "layer": "natural"})
        flat_image = client.call("game_screenshot")
        assert Path(flat_image["path"]).read_bytes().startswith(b"\x89PNG")
        assert flat_image["view"]["flatMap"] and flat_image["view"]["showGrid"] and flat_image["view"]["layer"] == "natural"

        initial_report = client.call("game_get_planet_diagnostics")
        assert initial_report["worldAvailable"] and initial_report["lastInterval"]["availability"] == "unavailable"
        outside = vacuum_position(image["reading"])
        client.call("game_set_view", {"positionMeters": outside, "flatMap": False, "showGrid": False})
        client.call("game_advance", {**boundary(state), "steps": 1})
        advanced = paused(client, run, 1)
        assert advanced["elapsedSeconds"] == "10" and advanced["view"] != flat_image["view"], advanced
        vacuum = client.call("game_query")["reading"]
        assert not vacuum["occupied"] and vacuum["depthMeters"] is None
        presented = client.call("game_get_state")["presented"]
        assert all(flat_image[key] == value for key, value in presented.items())
        assert presented["step"] == "0"
        assert Path(image["path"]).read_bytes() == pixels

        new_image = client.call("game_screenshot")
        assert Path(new_image["path"]).read_bytes().startswith(b"\x89PNG")
        assert all(new_image[key] == advanced[key] for key in IDENTITY)
        assert new_image["initializationVersion"] == advanced["initializationVersion"] == image["initializationVersion"]
        assert new_image["reading"]["positionMeters"] == outside and not new_image["reading"]["occupied"]
        report = client.call("game_get_planet_diagnostics", {"previous": initial_report["cursor"]})
        assert report["continuity"] == {"status": "adjacent"}, report
        assert report["lastInterval"]["availability"] == "available", report

        # Legacy binary save/load tools cleanly report disabled state while migrating to first-class history.
        client.call("game_save_planet", {"slot": "voronoi-smoke"}, expect_error=True)
        client.call("game_load_planet", {"slot": "voronoi-smoke"}, expect_error=True)

        # Check unsigned jump cap on acceptance, then pause cleanly
        capped = client.call("game_advance", {**boundary(advanced), "steps": MAXIMUM})
        assert capped["targetStep"] == advanced["stepCount"] and capped["phase"] == "running", capped
        client.call("game_pause")
        paused(client, advanced["runIdentity"])
    print("Captured orbital/flat-map samples, diagnostics, disabled storage and controls passed")
