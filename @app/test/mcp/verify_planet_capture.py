"""Check presented orbital globe captures, layers, flat map, selections, steps and portable archive storage."""

import hashlib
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

        # Portable zstd .drvplanet archive save/load + separate .drvsession immutability check.
        saved = client.call("game_save_planet", {"slot": "voronoi-smoke"})
        archive_meta = saved["archive"]
        archive_path = Path(archive_meta["archivePath"])
        session_path = Path(archive_meta["sessionPath"])
        assert archive_path.is_file() and session_path.is_file(), archive_meta
        assert archive_meta["checkpointStep"] == "1" and archive_meta["archiveMutated"] is True, archive_meta
        assert int(archive_meta["checkpointCount"]) >= 2, archive_meta
        archive_sha_before = hashlib.sha256(archive_path.read_bytes()).hexdigest()

        # Mutating view and re-saving at the same checkpoint updates only .drvsession without mutating .drvplanet.
        client.call("game_set_view", {"layer": "elevation", "zoom": 2.0})
        resaved = client.call("game_save_planet", {"slot": "voronoi-smoke"})
        assert resaved["archive"]["archiveMutated"] is False, resaved["archive"]
        assert hashlib.sha256(archive_path.read_bytes()).hexdigest() == archive_sha_before

        # Load checkpoint 0 via explicit path + checkpointStep, then reload slot (restoring step 1 and elevation view).
        loaded_zero = client.call("game_load_planet", {"path": str(archive_path), "checkpointStep": 0})
        assert loaded_zero["step"] == "0" and loaded_zero["seed"] == MAXIMUM, loaded_zero
        assert loaded_zero["archive"]["checkpointStep"] == "0", loaded_zero["archive"]

        loaded_slot = client.call("game_load_planet", {"slot": "voronoi-smoke"})
        assert loaded_slot["step"] == "1" and loaded_slot["elapsedSeconds"] == "10", loaded_slot
        assert loaded_slot["seed"] == MAXIMUM and loaded_slot["view"]["layer"] == "elevation", loaded_slot
        assert loaded_slot["view"]["zoom"] == 2.0 and loaded_slot["archive"]["loadDurationMilliseconds"] >= 0.0
        advanced = loaded_slot

        # Check unsigned jump cap on acceptance, then pause cleanly
        capped = client.call("game_advance", {**boundary(advanced), "steps": MAXIMUM})
        assert capped["targetStep"] == advanced["stepCount"] and capped["phase"] == "running", capped
        client.call("game_pause")
        paused(client, advanced["runIdentity"])
    print("Captured orbital/flat-map samples, diagnostics, portable archive storage and controls passed")
