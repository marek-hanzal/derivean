"""Compare two completed production receipts on the same grid, clock, fixed sites and globe ray."""

from argparse import ArgumentParser
import hashlib
import json
import math
from pathlib import Path

from archive_projection import check_projection
from diagnostic_archives import archived_points, inventory
from motion_material import RESULTANT, VELOCITY, check_trace
from planet_diagnostics import Diagnostic
from surface_color import display_color, globe_emission
from voxel_archives import physical_bytes


def observation(directory, step):
    name = f"jump-{step}"
    record = json.loads((directory / "writer" / f"{name}.json").read_text())
    state = record["sample"]
    assert state["step"] == str(step) and state["revision"] == str(step + 1), state
    (slot,) = (directory / "profile").rglob(f"slot-s09b-{name}.drvplanet")
    archive = slot.read_bytes()
    physical = physical_bytes(archive, state["runIdentity"])
    assert hashlib.sha256(physical).hexdigest() == record["physicalArchiveSha256"], slot
    reference = inventory(archive)
    diagnostic = Diagnostic()
    diagnostic.check_instant(record["diagnostic"], state)
    diagnostic.inventory(name, reference)
    points = list(archived_points(archive))
    views = record["views"]
    probes = {site: views[site] for site in ("near", "far", "inside")}
    geometry = check_projection(points, probes)
    for reading in probes.values():
        check_trace(reading, points)
    globe = views["globe"]
    temperature = globe["reading"]["temperatureKelvin"]
    expected = display_color(globe_emission(temperature))
    actual = globe["centralColors"][0]
    assert all(abs(channel - value) <= 1 for channel, value in zip(actual, expected)), (name, actual, expected)
    camera = {key: value for key, value in globe["view"].items() if key != "positionMeters"}
    fixed = {site: probes[site]["positionMeters"] for site in ("near", "far")}
    controls = {
        "sample": {key: state[key] for key in ("seed", "surfaceRefinements", "initialPointCount", "mixingAmplitude",
                                               "timeMode", "stepCount", "step", "elapsedSeconds", "revision")},
        "positionsMeters": fixed, "camera": camera, "viewport": globe["viewport"],
    }
    observed = record["diagnostic"]["instant"]["inventory"]
    values = {
        "massKilograms": reference["massKilograms"],
        "internalEnergyJoules": reference["internalEnergyJoules"],
        "kineticEnergyJoules": reference["kineticEnergyJoules"],
        "referenceRadiusMeters": geometry["referenceRadiusMeters"],
        "surfaceRadiusMeters": geometry["inside"]["radiusMeters"],
        "surfaceTemperatureKelvin": temperature,
        "maximumPressurePascals": observed["thermodynamics"]["pressurePascals"]["maximum"],
        "maximumResultantAccelerationMetersPerSecondSquared": observed["motion"][RESULTANT]["magnitude"],
    }
    for site in fixed:
        reading = probes[site]
        for field in ("ironMassPercent", "pressurePascals", "temperatureKelvin", "depthMeters"):
            values[f"{site}.{field}"] = reading[field]
        values[f"{site}.speedMetersPerSecond"] = math.hypot(*reading[VELOCITY])
        values[f"{site}.resultantAccelerationMetersPerSecondSquared"] = math.hypot(*reading[RESULTANT])
    local = views["local"]
    voxel = local["voxel"]
    values["voxelMinusMatterDistanceMeters"] = local["voxelMinusMatterDistanceMeters"]
    surface = {"globePixel": actual, "nativePixel": local["centralColor"], "voxelCoordinates": voxel["coordinates"],
               "textureIdentifier": voxel["texture"]["identifier"], "support": local["support"]["status"]}
    return controls, values, surface


def compare(first, second):
    sources = []
    measurements = []
    for directory in (first, second):
        report = json.loads((directory / "results.json").read_text())
        metrics = report["metrics"]["writer"]
        (creation,) = [duration for key, duration in metrics.items() if key.startswith("startSeconds-")]
        sources.append({key: report[key] for key in ("revision", "gameSha256", "settings", "platform")})
        measurements.append({"creationSeconds": creation, "jumpSeconds": metrics["jumpSeconds"],
                             "peakResidentBytes": metrics["peakResidentBytes"]})
    assert sources[0]["settings"] == sources[1]["settings"], sources
    results = {"builds": sources, "wallTimeAndMemory": measurements}
    for step in (0, 5):
        original, before, surface = observation(first, step)
        repeated, after, updated_surface = observation(second, step)
        assert original == repeated, (original, repeated)
        results[f"step{step}"] = {
            "controls": original, "surface": [surface, updated_surface],
            "before": before, "after": after, "difference": {key: after[key] - value for key, value in before.items()},
        }
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    options = parser.parse_args()
    print(json.dumps(compare(options.first, options.second), indent=2, allow_nan=False))
