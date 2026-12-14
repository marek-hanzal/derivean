"""Verify the spherical selection alongside the unchanged point and cube readings."""

import math

from verify_neighborhoods import vacuum_position


def verify_sphere_schema(schemas):
    radius = schemas["game_query"]["properties"]["radiusMeters"]
    assert radius["type"] == "number" and radius["exclusiveMinimum"] == 0
    for tool in ("game_set_view", "game_set_local_view", "game_query_local"):
        assert "radiusMeters" not in schemas[tool]["properties"], tool


def verify_sphere_queries(client, state, screen, surface):
    radius = {"radiusMeters": 1}
    assert "sphere" not in surface
    screen_probe = client.call("game_query", {**screen, **radius})
    screen_sphere = screen_probe.pop("sphere")
    assert screen_probe == surface, (screen_probe, surface)
    assert screen_sphere["radiusMeters"] == 1, screen_sphere
    assert {"point": surface["reading"]["point"], "positiveVolume": True} in screen_sphere["hits"], screen_sphere

    position = {"positionMeters": [math.fsum(axis) / 4 for axis in zip(*surface["reading"]["cornersMeters"])]}
    point = client.call("game_query", position)
    owner = point["reading"]["point"]
    cube = client.call("game_query", {**position, "halfWidthMeters": 1})
    both = client.call("game_query", {**position, "halfWidthMeters": 1, **radius})
    sphere = both.pop("sphere")
    assert both == cube, (both, cube)
    assert cube["reading"] == point["reading"] and owner == surface["reading"]["point"], point
    assert sphere["radiusMeters"] == 1, sphere
    assert sphere["candidates"] == sorted(set(sphere["candidates"])) and owner in sphere["candidates"], sphere
    assert sphere["hits"] == [{"point": owner, "positiveVolume": True}], sphere

    empty_position = {"positionMeters": vacuum_position(surface["reading"])}
    vacuum = client.call("game_query", {**empty_position, **radius})
    assert not vacuum["reading"]["occupied"], vacuum
    assert vacuum["sphere"] == {"radiusMeters": 1, "candidates": [], "hits": []}, vacuum

    for invalid_radius in (0, -1, True, None, "1"):
        client.call("game_query", {**position, "radiusMeters": invalid_radius}, expect_error=True)
    assert client.call("game_get_state") == state
