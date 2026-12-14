"""Compare a paused production planet's point, sphere, cut and local terrain through MCP."""

import argparse
import json
import math
from pathlib import Path
import statistics
import time

from boundaries import query_reply, sample, start
from restart_archives import Archives
from session import observe
from voxel_route import CENTER, leave, ready_frame, same_boundary
from voxel_sites import CAMERAS, capture_projection
from voxel_surface import exterior_plane

INTERIOR = [-2_496_000, 1_872_000, 2_340_000]
INTERFACE = [-2_269_132.8125, 1_872_000, 2_340_000]
VACUUM = [7_504_000, 1_872_000, 2_340_000]


def inspect_fixed(game, state, position, radii, supports_sphere):
    point = query_reply(game, state, positionMeters=position)
    assert "sphere" not in point and point["reading"]["positionMeters"] == position, point
    spheres = []
    if supports_sphere:
        previous = set()
        for radius in radii:
            probe = query_reply(game, state, positionMeters=position, radiusMeters=radius)
            sphere = probe.pop("sphere")
            assert probe == point and sphere["radiusMeters"] == radius, (point, probe, sphere)
            indices = [hit["point"] for hit in sphere["hits"]]
            candidates = sphere["candidates"]
            assert indices == sorted(set(indices)) and candidates == sorted(set(candidates)), sphere
            assert set(indices).issubset(candidates) and previous.issubset(indices), sphere
            previous = set(indices)
            spheres.append(sphere)
    return {"reading": point["reading"], "spheres": spheres}


def time_queries(game, reference, arguments, supports_sphere):
    requests = {"point": arguments}
    if supports_sphere:
        requests["sphere"] = {**arguments, "radiusMeters": 0.0625}
    expected = {name: game.client.call("game_query", request) for name, request in requests.items()}
    assert expected["point"]["reading"] == reference["reading"], expected
    batches = {name: [] for name in requests}
    for batch in range(7):
        names = list(requests)
        if batch % 2:
            names.reverse()
        for name in names:
            started = time.monotonic_ns()
            for _ in range(16):
                assert game.client.call("game_query", requests[name]) == expected[name]
            batches[name].append((time.monotonic_ns() - started) / 16_000)
    return {name: {"medianMicroseconds": statistics.median(values), "batchesMicroseconds": values}
            for name, values in batches.items()}


def inspect_views(game, state, supports_sphere):
    longitude, latitude = CAMERAS["unlit"]
    globe = game.call("game_set_view", longitudeRadians=longitude, latitudeRadians=latitude, layer="iron",
                      daylight=False, section=False, inspectorVisible=True, screen=CENTER)
    same_boundary(state, globe, None, "globe")
    globe_image = capture_projection(game, globe, "509-globe", None)
    surface = globe_image["reading"]
    position = surface["positionMeters"]
    radial = [value - center for value, center in zip(position, surface["centerOfMassMeters"])]
    inward = [value - component * 0.0625 / math.hypot(*radial) for value, component in zip(position, radial)]
    material = inspect_fixed(game, globe, inward, (0.0625, 0.5), supports_sphere)
    assert material["reading"]["occupied"] and material["reading"]["depthMeters"] > 0, material
    interface = inspect_fixed(game, globe, INTERFACE, (0.0625, 0.5), supports_sphere)

    cut = game.call("game_set_view", positionMeters=INTERFACE, section=True, sectionAngleRadians=0.23, sectionZoom=1.25)
    same_boundary(state, cut, None, "interface cut")
    cut_image = capture_projection(game, cut, "509-cut", None)
    assert cut_image["reading"] == interface["reading"], (cut_image, interface)
    assert inspect_fixed(game, cut, INTERFACE, (0.0625, 0.5), supports_sphere) == interface

    cut = game.call("game_set_view", positionMeters=position)
    assert inspect_fixed(game, cut, inward, (0.0625, 0.5), supports_sphere) == material
    exterior = exterior_plane(position, material["reading"]["cornersMeters"])
    local = ready_frame(game, cut, "509-local", None, {"enabled": True}, fixed_matter=material["reading"],
                        surface=exterior)
    assert inspect_fixed(game, cut, inward, (0.0625, 0.5), supports_sphere) == material
    assert inspect_fixed(game, cut, INTERFACE, (0.0625, 0.5), supports_sphere) == interface
    leave(game, cut, "509-local", None)
    return {"globe": globe_image, "section": cut_image, "local": local,
            "surfaceInterior": material, "interface": interface}


def compare_baseline(baseline, candidate):
    assert not baseline["withSphere"] and candidate["withSphere"], (baseline["withSphere"], candidate["withSphere"])
    observed = (baseline, candidate)
    samples = [{key: value for key, value in receipt["sample"].items() if key != "runIdentity"} for receipt in observed]
    assert samples[0] == samples[1], samples
    for site in ("interior", "vacuum"):
        assert baseline[site]["reading"] == candidate[site]["reading"], site
    for site in ("interface", "surfaceInterior"):
        assert baseline["views"][site]["reading"] == candidate["views"][site]["reading"], site
    for view in ("globe", "section", "local"):
        assert baseline["views"][view] == candidate["views"][view], view


def verify(binary, destination, baseline):
    destination.mkdir()
    archives = Archives(destination / "profile")
    with observe(binary, destination / "mcp", required_tools=("game_set_local_view", "game_query_local"),
                 environment=archives.environment) as game:
        definitions = game.client.request("tools/list")["result"]["tools"]
        query_schema = next(tool["inputSchema"] for tool in definitions if tool["name"] == "game_query")
        supports_sphere = "radiusMeters" in query_schema["properties"]
        state = start(game, count=16, target=5)
        assert state["initialPointCount"] == 800 and state["pointCount"] == 802, state
        view = inspect_views(game, state, supports_sphere)
        current = game.call("game_get_state")
        interior = inspect_fixed(game, current, INTERIOR, (0.0625, 0.5), supports_sphere)
        vacuum = inspect_fixed(game, current, VACUUM, (0.0625, 0.5), supports_sphere)
        assert interior["reading"]["occupied"] and not vacuum["reading"]["occupied"], (interior, vacuum)
        if supports_sphere:
            assert all(len(sphere["hits"]) == 1 for sphere in interior["spheres"]), interior
            assert all(not sphere["hits"] for sphere in vacuum["spheres"]), vacuum
            assert all({hit["point"] for hit in sphere["hits"] if hit["positiveVolume"]} == {402, 403}
                       for sphere in view["interface"]["spheres"]), view["interface"]
        else:
            game.reject("game_query", positionMeters=INTERFACE, radiusMeters=0.0625)
        timings = time_queries(game, view["interface"], {"positionMeters": INTERFACE}, supports_sphere)
        assert game.call("game_get_state") == current
        receipt = {"sample": sample(state), "withSphere": supports_sphere, "views": view, "interior": interior,
                   "vacuum": vacuum, "timings": timings}
    receipt["metrics"] = game.metrics
    (destination / "receipt.json").write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    if baseline is not None:
        compare_baseline(json.loads(baseline.read_text()), receipt)
        print("Baseline and candidate match across point readings, the cut, and local terrain", flush=True)
    print(json.dumps({key: receipt[key] for key in ("sample", "withSphere", "timings")}, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--baseline", type=Path, help="compare with a receipt.json from the baseline binary")
    options = parser.parse_args()
    verify(options.binary.resolve(), options.destination.resolve(), options.baseline)
