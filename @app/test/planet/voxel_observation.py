"""Check the view, selected voxel, S01 contact and support from one frame."""

import math

from boundaries import sample
from readings import check_height
from voxel_surface import REGION_VOXELS_PER_EDGE, VOXEL_EDGE_METERS, check_surface_ray, coordinate_tolerance, point_on_ray

CAMERA_FIELDS = ("focusMeters", "spanMeters", "voxelEdgeMeters", "daylight", "camera")
REGION_TIMINGS = ("geometryMilliseconds", "collisionMilliseconds", "firstReadyMilliseconds", "completeMilliseconds")
LIGHT_FIELDS = ("irradianceWattsPerSquareMeter", "halfResponseWattsPerSquareMeterSteradian")
BACKGROUND_COLOR = (12, 16, 21)  # DrawDesktop.cpp clear color in the UNORM8 screenshot.
FACES = ("negativeX", "positiveX", "negativeY", "positiveY", "negativeZ", "positiveZ")


def canonical_coordinates(coordinates):
    assert len(coordinates) == 3, coordinates
    assert all(isinstance(value, str) and value == str(int(value)) for value in coordinates), coordinates
    return coordinates


def region_coordinates(coordinates):
    return [str(int(value) // REGION_VOXELS_PER_EDGE) for value in coordinates]


def check_distance(contact, ray):
    distance = contact["distanceMeters"]
    assert math.isfinite(distance) and 0 <= distance <= ray["maximumDistanceMeters"], (contact, ray)
    position = contact["positionMeters"]
    projected = point_on_ray(ray, distance)
    assert math.dist(position, projected) <= coordinate_tolerance(position, projected), (contact, ray, projected)


def check_voxel_face(contact, coordinates):
    position = contact["positionMeters"]
    lower = [int(value) * VOXEL_EDGE_METERS for value in coordinates]
    tolerance = coordinate_tolerance(position, lower)
    assert all(-tolerance <= value - edge <= VOXEL_EDGE_METERS + tolerance for value, edge in zip(position, lower)), (
        contact, lower, tolerance
    )
    face = FACES.index(contact["face"])
    axis, side = divmod(face, 2)
    assert abs(position[axis] - (lower[axis] + side * VOXEL_EDGE_METERS)) <= tolerance, (contact, lower, tolerance)


def check_camera_ray(camera, screen, ray):
    horizontal, vertical = screen
    origin = [
        math.fsum((base, center, toward * camera["depthMeters"] / 2,
                   right * (horizontal - 0.5) * camera["widthMeters"], up * (0.5 - vertical) * camera["heightMeters"]))
        for base, center, toward, right, up in zip(
            camera["originMeters"], camera["centerRelativeMeters"], camera["towardCamera"], camera["right"], camera["up"]
        )
    ]
    assert math.dist(ray["originMeters"], origin) <= coordinate_tolerance(origin), (ray, origin, camera)
    assert ray["direction"] == [-value for value in camera["towardCamera"]], (ray, camera)
    assert ray["maximumDistanceMeters"] == camera["depthMeters"], (ray, camera)


def night_pixels(texture, half_response):
    # The display transform in VoxelTerrain.frag.slang uses peak response and sRGB.
    radiance = [max(0, channel) for channel in texture["emissionAndGloss"][:3]]
    peak = max(radiance)
    linear = [channel / (half_response + peak) for channel in radiance]
    return tuple(
        round(255 * (12.92 * value if value <= 0.0031308 else 1.055 * value ** (1 / 2.4) - 0.055))
        for value in linear
    )


def inspect_local_frame(game, state, frame, presented, center_color, day_seconds, *, initial_probe, surface):
    local = frame["localTerrain"]
    camera = {key: local[key] for key in CAMERA_FIELDS}
    frame_number = frame["frameNumber"]
    assert 0 < int(frame_number) and str(int(frame_number)) == frame_number == presented["frameNumber"], (frame, presented)
    for observation in (state["localTerrain"], presented["localTerrain"], local):
        assert observation["phase"] == "ready", observation
        assert observation["requestedRevision"] == state["revision"], observation
        assert (observation["runIdentity"], observation["revision"]) == (state["runIdentity"], state["revision"]), observation
        assert observation["selectionIdentity"] == local["selectionIdentity"], (observation, local)
        assert {key: observation[key] for key in CAMERA_FIELDS} == camera, (observation, camera)
    assert camera["voxelEdgeMeters"] == VOXEL_EDGE_METERS, camera
    viewport = frame["viewport"]
    width, height = viewport["width"], viewport["height"]
    assert camera["camera"]["widthPixels"] == width and camera["camera"]["heightPixels"] == height, frame
    assert camera["camera"]["metersPerPixel"] == camera["spanMeters"] / max(width, height), camera
    regions = local["regions"]
    region_count = int(regions["regionCount"])
    face_count = int(regions["surfaceFaceCount"])
    assert region_count > 0 and int(regions["readyRegionCount"]) == region_count, regions
    assert 0 <= int(regions["reusedRegionCount"]) <= region_count and face_count >= 0, regions
    metrics = {
        "regionCount": region_count,
        "reusedRegionCount": int(regions["reusedRegionCount"]),
        "faceCount": face_count,
        "nativeFaceAreaSquareMeters": face_count * VOXEL_EDGE_METERS ** 2,
    }
    for timing in REGION_TIMINGS:
        value = regions.get(timing)
        if value is not None:
            assert math.isfinite(value) and value >= 0, (timing, value)
            metrics[timing] = value
    for timing in ("geometryMilliseconds", "collisionMilliseconds"):
        assert timing in metrics, (timing, regions)
    for timing in ("appearanceMilliseconds", "frameMilliseconds"):
        value = local[timing]
        assert math.isfinite(value) and value >= 0, (timing, value)
        metrics[timing] = value

    lighting = {key: local[key] for key in LIGHT_FIELDS}
    assert all(math.isfinite(value) and value >= 0 for value in lighting.values()), lighting
    assert lighting["halfResponseWattsPerSquareMeterSteradian"] > 0, lighting
    lighting["towardLight"] = local["towardLight"]
    # Daylight gates direct irradiance. Even in the emission-only view the direction follows the clock.
    assert len(lighting["towardLight"]) == 3, lighting
    assert abs(math.hypot(*lighting["towardLight"]) - 1) <= 16 * math.ulp(1.0), lighting
    if not camera["daylight"]:
        assert lighting["irradianceWattsPerSquareMeter"] == 0, lighting
        assert "directLightOccluded" not in local and "starDistanceMeters" not in local, local

    # Query the exact pixel whose colour was read. The centre of an even-sized viewport is between pixels.
    screen = [(width // 2 + 0.5) / width, (height // 2 + 0.5) / height]
    observed = game.call("game_query_local", screen=screen)
    assert sample(observed, day_seconds=day_seconds) == sample(state, day_seconds=day_seconds), observed
    assert {key: observed["localTerrain"][key] for key in CAMERA_FIELDS} == camera, observed
    for observation in (state["localTerrain"], presented["localTerrain"], observed["localTerrain"]):
        assert {field: observation[field] for field in lighting} == lighting, (lighting, observation)
    assert observed["localTerrain"]["selectionIdentity"] == local["selectionIdentity"], observed
    if not state["headless"]:
        assert observed["frameNumber"] == frame_number, (frame, observed)
    check_camera_ray(camera["camera"], screen, observed["ray"])
    probe = check_local_query(game, state, observed, day_seconds, initial_probe)
    if surface:
        probe["planarCheck"] = check_surface_ray(probe, surface)
    if probe["collision"]["status"] == "hit":
        assert face_count > 0, regions
        if lighting["irradianceWattsPerSquareMeter"] == 0:
            expected = night_pixels(probe["voxel"]["texture"], lighting["halfResponseWattsPerSquareMeterSteradian"])
            assert any(expected) and all(abs(pixel - reference) <= 1 for pixel, reference in zip(center_color, expected)), (
                "night pixel", center_color, expected, probe["voxel"]
            )
    elif surface and lighting["irradianceWattsPerSquareMeter"] == 0:
        assert center_color == BACKGROUND_COLOR, ("voxel miss pixel", center_color, probe)
    evidence = {**camera, **lighting, **probe, "centralColor": center_color}
    return evidence, metrics


def check_local_query(game, state, observed, day_seconds, initial_probe):
    probe = {key: observed[key] for key in ("ray", "matter", "selection", "collision", "support")}
    ray = probe["ray"]
    assert abs(math.hypot(*ray["direction"]) - 1) <= 8 * math.ulp(1.0), ray
    assert math.isfinite(ray["maximumDistanceMeters"]) and ray["maximumDistanceMeters"] > 0, ray

    for key in ("matter", "selection", "collision", "support"):
        status = probe[key]["status"]
        assert status in ("hit", "miss"), (key, probe)
        if key in ("matter", "selection") and initial_probe:
            assert status == "hit", (key, probe)
    if probe["matter"]["status"] == "hit":
        check_distance(probe["matter"], ray)
        reading = observed["reading"]
        assert reading["occupied"] and reading["depthMeters"] == 0, reading
        check_height(reading)
        probe["matter"] = {**probe["matter"], "reading": reading}

    # Current production S04 supplies phases, without certified structural strength.
    assert probe["support"]["status"] == "miss", probe["support"]
    assert probe["selection"]["status"] == probe["collision"]["status"], probe
    if probe["selection"]["status"] == "hit":
        check_distance(probe["collision"], ray)
        assert not probe["collision"]["hasVerifiedSupport"], probe["collision"]
        coordinates = canonical_coordinates(probe["selection"]["voxelCoordinates"])
        assert probe["collision"]["voxelCoordinates"] == coordinates, probe
        check_voxel_face(probe["collision"], coordinates)
        voxel = observed["voxel"]
        assert voxel["status"] == "occupied" and voxel["coordinates"] == coordinates, voxel
        assert voxel["regionCoordinates"] == region_coordinates(coordinates), voxel
        assert probe["collision"]["face"] in voxel["exposedFaces"], (probe, voxel)
        assert voxel["volumeContributions"] and voxel["exposedContributions"], voxel
        fixed = game.call("game_query_local", voxelCoordinates=coordinates)
        assert sample(fixed, day_seconds=day_seconds) == sample(state, day_seconds=day_seconds), fixed
        assert fixed["voxel"] == voxel, (coordinates, fixed["voxel"], voxel)
        texture = voxel["texture"]
        assert str(int(texture["identifier"])) == texture["identifier"], texture
        assert 0 <= texture["liquidVolumeFraction"] <= 1, texture
        assert all(item["areaSquareMeters"] > 0 for item in voxel["exposedContributions"]), voxel
        assert texture["sourcePoint"] in {item["point"] for item in voxel["exposedContributions"]}, voxel
        if probe["matter"]["status"] == "hit":
            probe["voxelMinusMatterDistanceMeters"] = probe["collision"]["distanceMeters"] - probe["matter"]["distanceMeters"]
        probe["voxel"] = voxel
    if initial_probe:
        origin = ray["originMeters"]
        empty_coordinates = [str(math.floor(value / VOXEL_EDGE_METERS)) for value in origin]
        empty = game.call("game_query_local", voxelCoordinates=empty_coordinates)
        assert sample(empty, day_seconds=day_seconds) == sample(state, day_seconds=day_seconds), empty
        assert empty["voxel"] == {
            "status": "empty", "coordinates": empty_coordinates, "regionCoordinates": region_coordinates(empty_coordinates)
        }, empty
        probe["empty"] = empty["voxel"]
    return probe
