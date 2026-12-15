"""Check production local terrain control over the headless game socket."""

import time


LOCAL_ACTIONS = {"enabled", "positionMeters", "orbitRadians", "zoomFactor", "panMeters", "daylight", "screen",
                 "flight", "lookRadians", "speedDoublings", "flySeconds", "flyToSurface"}
BORDER = [str(-(2**63)), str(2**63 - 1), -9007199254740991]
BOUNDARY_FIELDS = ("runIdentity", "revision", "timeMode", "elapsedSeconds", "ageYears")


def verify_local_schemas(schemas):
    edit = schemas["game_set_local_view"]
    assert edit["minProperties"] == edit["maxProperties"] == 1, edit
    assert set(edit["properties"]) == LOCAL_ACTIONS, edit
    query = schemas["game_query_local"]
    assert set(query["properties"]) == {"screen", "voxelCoordinates"}, query
    assert set(query["not"]["required"]) == {"screen", "voxelCoordinates"}, query


def ready(client, boundary):
    deadline = time.monotonic() + 60
    while time.monotonic() < deadline:
        state = client.call("game_get_state")
        local = state["localTerrain"]
        assert all(state[field] == boundary[field] for field in BOUNDARY_FIELDS), state
        assert local["phase"] != "failed", local
        if local["phase"] == "ready":
            assert local["runIdentity"] == state["runIdentity"], local
            assert local["requestedRevision"] == local["revision"] == state["revision"], local
            assert local["voxelEdgeMeters"] == 0.125 and local["camera"]["metersPerPixel"] > 0, local
            assert local["regions"]["regionCount"] == local["regions"]["readyRegionCount"] > 0, local
            return local
        time.sleep(0.03)
    raise AssertionError(f"Local terrain did not reach the committed revision: {local}")


def verify_local_terrain(client):
    initial = client.call("game_get_state")
    assert initial["headless"] and initial["worldAvailable"] and "presented" not in initial
    assert "positionMeters" in initial["view"], initial
    inactive = client.call("game_query_local")
    assert inactive["localTerrain"]["phase"] == "inactive", inactive
    assert inactive["selection"]["status"] == "unavailable", inactive
    for arguments in ({}, {"flyToSurface": "crosshair"}, {"flyToSurface": "map"}, {"flyToSurface": True},
                      {"enabled": True, "zoomFactor": 2}, {"zoomFactor": 0}, {"zoomFactor": True},
                      {"orbitRadians": [0]}, {"screen": [1.01, 0]}, {"panMeters": [0, None]}):
        client.call("game_set_local_view", arguments, expect_error=True)
    for coordinate in (2**53, -(2**53), 2**64 - 1, str(2**63), str(-(2**63) - 1), "-0", "-01", "+1", True, 0.25):
        client.call("game_query_local", {"voxelCoordinates": [coordinate, 0, 0]}, expect_error=True)
    client.call("game_query_local", {"screen": [0.5, 0.5], "voxelCoordinates": BORDER}, expect_error=True)
    assert client.call("game_get_state") == initial

    outside = client.call("game_query_local", {"voxelCoordinates": BORDER})["voxel"]
    assert outside == {"coordinates": [str(value) for value in BORDER], "status": "unavailable"}, outside
    client.call("game_set_local_view", {"enabled": True})
    original = ready(client, initial)
    client.call("game_set_local_view", {"daylight": False})
    assert not client.call("game_get_state")["localTerrain"]["daylight"]
    query = client.call("game_query_local")
    assert all(query[field] == initial[field] for field in BOUNDARY_FIELDS), query
    assert query["selection"]["status"] == query["collision"]["status"] == query["matter"]["status"] == "hit", query
    assert query["collision"]["representation"] == "nativeVoxelFaces", query
    assert query["support"]["representation"] == "verifiedSupport", query
    assert query["support"]["status"] == "miss" and not query["collision"]["hasVerifiedSupport"], query
    assert query["reading"]["occupied"] and query["reading"]["depthMeters"] == 0, query
    voxel = query["voxel"]
    address = {"voxelCoordinates": voxel["coordinates"]}
    assert voxel["status"] == "occupied" and voxel["coordinates"] == query["collision"]["voxelCoordinates"], query
    assert query["collision"]["face"] in voxel["exposedFaces"] and voxel["texture"]["identifier"].isdecimal(), query
    assert client.call("game_query_local", address)["voxel"] == voxel
    picked = client.call("game_set_local_view", {"screen": [0.5, 0.5]})["localTerrain"]["selection"]
    assert picked["voxelCoordinates"] == voxel["coordinates"], picked
    fixed = client.call("game_query", {"positionMeters": initial["view"]["positionMeters"]})
    assert fixed["revision"] == initial["revision"], fixed

    client.call("game_set_local_view", {"orbitRadians": [0.2, -0.5]})
    turned = ready(client, initial)
    assert turned["camera"]["towardCamera"] != original["camera"]["towardCamera"], turned
    client.call("game_set_local_view", {"zoomFactor": 1.25})
    assert ready(client, initial)["spanMeters"] < turned["spanMeters"]
    client.call("game_set_local_view", {"panMeters": [0.1, -0.1]})
    shifted = ready(client, initial)
    assert shifted["focusMeters"] != turned["focusMeters"], shifted
    assert client.call("game_query_local", address)["voxel"] == voxel
    client.call("game_set_local_view", {"enabled": False})
    assert client.call("game_get_state") == initial
    print("Headless local view, fixed voxel identity, physical ray and separate support passed")


def verify_local_frame(client):
    client.call("game_set_view", {"section": False})
    boundary = client.call("game_set_view", {"screen": [0.5, 0.5]})
    client.call("game_set_local_view", {"enabled": True})
    client.call("game_set_local_view", {"daylight": False})
    ready(client, boundary)
    first = client.call("game_screenshot")
    planet = client.call("game_get_state")["presented"]
    assert all(planet[key] == first[key] for key in ("frameNumber", "revision", "viewport")), (first, planet)
    local = first["localTerrain"]
    assert local["frameMilliseconds"] > 0 and local["appearanceMilliseconds"] >= 0, local
    assert local["irradianceWattsPerSquareMeter"] == 0 and local["halfResponseWattsPerSquareMeterSteradian"] > 0, local
    assert planet["localTerrain"] == {key: value for key, value in local.items() if key != "frameMilliseconds"}, planet
    client.call("game_set_local_view", {"orbitRadians": [0.1, -0.2]})
    ready(client, boundary)
    second = client.call("game_screenshot")
    assert int(second["frameNumber"]) > int(first["frameNumber"]), (first, second)
    assert second["revision"] == first["revision"], (first, second)
    assert second["localTerrain"]["camera"]["towardCamera"] != local["camera"]["towardCamera"], second
    client.call("game_set_local_view", {"enabled": False})
