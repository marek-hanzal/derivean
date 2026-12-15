"""Measure one fixed XYZ site and its native flight pixel against the same saved S01 boundary."""

import math
import os
import subprocess
from pathlib import Path

from archive_projection import check_projection
from boundaries import query
from motion_material import check_trace
from readings import site
from surface_color import display_color, globe_emission
from verify_flight import ready
from views import edit
from voxel_observation import check_distance, check_voxel_face
from voxel_route import CENTER, same_view
from voxel_surface import VOXEL_EDGE_METERS, check_surface_ray, coordinate_tolerance, exterior_plane

# Directions with native coverage around the same initial eye throughout both 50 s histories.
SITES = {"east": (2.6, 0.9), "west": (-0.1, 0.3)}
EXPOSURE = "halfResponseWattsPerSquareMeterSteradian"
HALF_RESPONSE = 100_000  # W/(m² sr), docs/planetary-light.md, Camera response.


def capture(game, name):
    frame = game.call("game_screenshot")
    source = Path(frame["path"])
    assert source.parent == game.endpoint.parent and not source.is_symlink(), source
    destination = game.directory / f"{name}.png"
    with destination.open("xb") as stream:
        stream.write(source.read_bytes())
    # Decode the PNG with Windows' System.Drawing. Stay outside the crosshair overlay.
    area = frame.get("viewport", {"x": 0, "y": 0, "width": frame["width"], "height": frame["height"]})
    column, row = area["width"] * 9 // 16, area["height"] // 2
    script = """
    $ErrorActionPreference = 'Stop'
    Add-Type -AssemblyName System.Drawing
    $image = [System.Drawing.Bitmap]::new($env:REPLAY_IMAGE)
    try {
        $pixel = $image.GetPixel(%d, %d)
        $image.Width, $image.Height, $pixel.R, $pixel.G, $pixel.B
    } finally { $image.Dispose() }
    """ % (area["x"] + column, area["y"] + row)
    values = subprocess.check_output(["powershell.exe", "-NoProfile", "-NonInteractive", "-Command", script],
                                     env=dict(os.environ, REPLAY_IMAGE=str(destination.resolve())), timeout=15)
    width, height, *pixel = map(int, values.split())
    assert (width, height) == (frame["width"], frame["height"]) and len(pixel) == 3, frame
    screen = [(column + 0.5) / area["width"], (row + 0.5) / area["height"]]
    game.record(image=destination.name, screen=screen, pixel=pixel)
    return frame, (screen, pixel)


def fixed_site(game, globe, initial):
    surface = query(game, globe, screen=CENTER)
    position = surface["positionMeters"]
    entry = surface["crossings"][0]
    assert entry["entering"] and entry["positionMeters"] == position == globe["view"]["positionMeters"], entry
    assert surface["depthMeters"] == 0 and entry["point"] == surface["point"], surface
    radius = math.dist(position, surface["centerOfMassMeters"])
    # Bury the fixed XYZ by eight native voxels at formation. Never move it with the owner.
    fixed = initial["fixed"]["positionMeters"] if initial else [
        value + (center - value) * 8 * VOXEL_EDGE_METERS / radius
        for value, center in zip(position, surface["centerOfMassMeters"])
    ]
    return site(game, globe, fixed), surface, radius


def check_saved_sites(points, visits):
    geometry = check_projection(points, {name: visit["fixed"] for name, visit in visits.items()})
    for name, visit in visits.items():
        for field in ("fixed", "surface", "rayReading"):
            check_trace(visit[field], points)
        surface = visit["surface"]
        assert geometry[name]["surfacePoint"] == visit["fixed"]["point"] == surface["point"], (geometry, surface)
        tolerance = coordinate_tolerance(surface["positionMeters"])
        assert abs(visit["radiusMeters"] - geometry[name]["radiusMeters"]) <= tolerance, (geometry, visit)


def check_camera(initial, camera, shift):
    assert camera["projection"] == "perspective" and camera["speedMetersPerSecond"] == 1, camera
    if not initial:
        return
    original = initial["camera"]
    # Entry is 1.5 m from the surface. Correcting radius along the eye radial instead of
    # the surface radial leaves at most this parallax plus planetary coordinate roundoff.
    tolerance = coordinate_tolerance(original["eyeMeters"]) + 1.5 * abs(shift) / initial["radiusMeters"]
    assert math.dist(camera["eyeMeters"], original["eyeMeters"]) <= tolerance, (camera, original, tolerance)
    for field in ("forward", "up", "right"):
        assert math.dist(camera[field], original[field]) <= 2 * tolerance / initial["radiusMeters"] + 64 * math.ulp(1.), (
            field, camera, original
        )
    for field in ("viewport", "tangentHalfVertical"):
        assert camera[field] == original[field], (field, camera, original)


def check_pixel(game, globe, visible, screen, pixel, surface):
    observed = game.call("game_query_local", screen=screen)
    same_view(globe, observed, None, "native ray")
    assert observed["localTerrain"] == visible, observed
    for field in ("matter", "selection", "collision"):
        assert observed[field]["status"] == "hit", (field, observed)
    for field in ("matter", "collision"):
        check_distance(observed[field], observed["ray"])
    contact = observed["collision"]
    voxel = observed["voxel"]
    assert observed["selection"]["voxelCoordinates"] == voxel["coordinates"] == contact["voxelCoordinates"], observed
    check_voxel_face(contact, voxel["coordinates"])
    assert contact["face"] in voxel["exposedFaces"] and not contact["hasVerifiedSupport"], contact
    # Restrict the independent planar bound to the native segment, excluding the far side of the planet.
    ray = dict(observed["ray"], maximumDistanceMeters=observed["nativeRayMaximumDistanceMeters"])
    plane = exterior_plane(surface["positionMeters"], surface["cornersMeters"])
    check_surface_ray(dict(observed, ray=ray), plane)
    reading = observed["reading"]
    assert reading["positionMeters"] == observed["matter"]["positionMeters"] and reading["depthMeters"] == 0, reading
    texture = voxel["texture"]
    assert texture["sourcePoint"] == reading["point"] == surface["point"], (texture, reading, surface)
    assert texture["temperatureKelvin"] == reading["temperatureKelvin"] == surface["temperatureKelvin"], texture
    assert texture["component"] == next(item["component"] for item in reading["components"] if item["name"] == "forsterite")
    # Same 0.5 emissivity as the independently integrated grey globe, docs/voxel-material.md.
    emission = globe_emission(reading["temperatureKelvin"])
    exported = texture["emissionAndGloss"][:3]
    # Allow one binary32 epsilon for texture storage and independent integration. Zero must match exactly.
    for channel, reference in zip(exported, emission, strict=True):
        assert math.isfinite(reference) and math.isclose(channel, reference, rel_tol=2**-23, abs_tol=0), (
            "linear radiance W/(m² sr)", exported, emission
        )
    assert visible[EXPOSURE] == HALF_RESPONSE, visible[EXPOSURE]
    expected = display_color(emission, half_response=HALF_RESPONSE)
    # Leave one code of rounding tolerance on either side of an unsaturated channel.
    assert any(1 < channel < 254 for channel in expected), expected
    projected = display_color(exported, half_response=HALF_RESPONSE)
    for measured in (projected, pixel):
        assert all(abs(value - target) <= 1 for value, target in zip(measured, expected, strict=True)), (
            measured, expected, texture
        )
    picked = game.call("game_set_local_view", screen=screen)
    same_view(globe, picked, None, "selection")
    local = picked["localTerrain"]
    assert local["selection"]["voxelCoordinates"] == voxel["coordinates"] and local["reading"] == reading, local
    return {"pixel": pixel, "expected": expected, "voxel": voxel, "contact": contact, "rayReading": reading,
            "voxelMinusMatterDistanceMeters": contact["distanceMeters"] - observed["matter"]["distanceMeters"]}


def visit(game, state, name, initial):
    longitude, latitude = SITES[name]
    globe = edit(game, state, longitudeRadians=longitude, latitudeRadians=latitude, zoom=1, daylight=False,
                 section=False, inspectorVisible=False, screen=CENTER)
    fixed, surface, radius = fixed_site(game, globe, initial)
    shift = radius - initial["radiusMeters"] if initial else 0
    entered = game.call("game_set_local_view", flight=True)
    same_view(globe, entered, None, "entry")
    if shift:
        moved = game.call("game_set_local_view", flySeconds=[0, 0, -shift])
        same_view(globe, moved, None, "fixed eye")
    camera = ready(game, globe)
    check_camera(initial, camera, shift)
    label = f"{name}-{state['elapsedSeconds']}"
    frame, (screen, pixel) = capture(game, label)
    current = game.call("game_get_state")
    presented = current["presented"]
    for result in (current, frame, presented):
        same_view(globe, result, None, label)
    assert frame["frameNumber"] == presented["frameNumber"] and frame["viewport"] == camera["viewport"], frame
    visible = dict(frame["localTerrain"])
    assert visible.pop("frameMilliseconds") > 0
    assert visible == presented["localTerrain"] == current["localTerrain"], visible
    assert visible["phase"] == "ready" and visible["selectionIdentity"] == entered["localTerrain"]["selectionIdentity"]
    assert visible["requestedRevision"] == visible["revision"] == state["revision"], visible
    assert visible["runIdentity"] == state["runIdentity"] and visible["camera"] == camera, visible
    assert visible["voxelEdgeMeters"] == VOXEL_EDGE_METERS
    assert not visible["daylight"] and visible["irradianceWattsPerSquareMeter"] == 0
    evidence = check_pixel(game, globe, visible, screen, pixel, surface)
    left = game.call("game_set_local_view", flight=False)
    same_view(globe, left, None, "leave flight")
    assert "localTerrain" not in left, left
    return {"fixed": fixed, "speedMetersPerSecond": math.hypot(*fixed["velocityMetersPerSecond"]),
            "surface": surface, "radiusMeters": radius, "radialShiftMeters": shift, "camera": camera,
            EXPOSURE: visible[EXPOSURE], "screen": screen, **evidence}
