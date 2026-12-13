"""Independent interval and support calculations for the material and player checks."""

import math


def point_is_empty(volume, nominal_empty):
    terrain = volume.get("terrain")
    if terrain is None:
        return nominal_empty
    elevation = -volume["depthMeters"]
    top = terrain["surfaceHeightMeters"]
    assert math.isfinite(top) and terrain["depthBelowSurfaceMeters"] == top - elevation
    floor, ceiling = terrain["floorHeightMeters"], terrain["ceilingHeightMeters"]
    assert (floor is None) == (ceiling is None)
    if floor is not None:
        assert floor < ceiling < top and terrain["faultMarkerIndex"] is not None
    sheltered = floor is not None and floor <= elevation < ceiling
    empty = elevation >= top or sheltered
    assert terrain["insideGap"] == sheltered and terrain["containsPoint"] != empty
    profile = volume["materialProfile"]
    assert terrain["ownerAddress"] == profile["ownerAddress"] and terrain["materialState"] == profile["state"]
    return empty


def verify_support(client, player, mean):
    coordinates = player["groundCoordinates"]
    site = client.call("game_get_planet_cell", {**coordinates, "depthMeters": 0.0})
    assert site["cellIndex"] == player["groundCellIndex"]
    terrain = site["volume"].get("terrain")
    heights = {"topLayer": terrain["surfaceHeightMeters"] if terrain else mean}
    if terrain and terrain["floorHeightMeters"] is not None:
        heights.update(floorLayer=terrain["floorHeightMeters"], ceilingLayer=terrain["ceilingHeightMeters"])
    layers = {name: int(math.copysign(math.floor(abs(value) * 8 + 0.5), value)) for name, value in heights.items()}
    if layers.get("ceilingLayer") == layers["topLayer"]:
        layers = {"topLayer": layers["floorLayer"]}
    elif layers.get("floorLayer") == layers.get("ceilingLayer"):
        layers = {"topLayer": layers["topLayer"]}
    assert player["voxelColumn"] == layers, (coordinates, layers, player["voxelColumn"])
    feet = player["groundElevationMeters"] + player["altitudeMeters"]
    below = "floorLayer" in layers and feet < layers["ceilingLayer"] / 8
    expected = layers["floorLayer" if below else "topLayer"] / 8
    assert player["groundElevationMeters"] == expected, (coordinates, heights, player["groundElevationMeters"], expected)
