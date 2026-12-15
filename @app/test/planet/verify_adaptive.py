"""Verify adaptive production planets by the private MCP socket and a separate CPU reader."""

import hashlib
import math
import platform
import subprocess
import sys
import tempfile
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path

from archive_projection import check_initial, check_projection
from boundaries import advance, start
from diagnostic_archives import archived_points, close_inventory, inventory
from motion_material import RESULTANT, VELOCITY, check_kinetic, check_trace
from neighborhoods import HALF_WIDTHS, read_neighborhood, read_neighborhoods
from planet_interfaces import child_coverage, detail_position, interface_positions, read_interface
from readings import compare_engine, vacuum
from restart_archives import Archives
from restart_storage import STORAGE_TOOLS
from restart_views import inspect
from session import observe
from verify import digest
from verify_restart import OUTPUT, REFINEMENTS, ROOT, write_report
from views import capture, edit
from voxel_archives import compare, material_tables, retain

CHECK_STEP = 5


def compare_cpu(executable, directory, label, state, observation):
    reading = observation["readings"]["near"]
    reference = compare_engine(executable, directory, state, reading, filename=f"{label}-cpu.json")
    observed = observation["neighborhoods"]["near"]
    assert tuple(item["halfWidthMeters"] for item in reference) == HALF_WIDTHS, reference
    errors = []
    for expected, actual in zip(reference, observed):
        differences = {"halfWidthMeters": actual["halfWidthMeters"]}
        # This reader scans the tetrahedra independently and uses a separate polyhedron clipper.
        # The production path clips in local coordinates and rounds analytic moments to binary64.
        for key in (
            "queryCubicMeters", "occupiedCubicMeters", "massKilograms", "internalEnergyJoules",
            "occupiedMeanDensityKilogramsPerCubicMeter", "massWeightedTemperatureKelvin", "liquidMassPercent",
            "volumeWeightedPressurePascals",
        ):
            compare_integral(label, key, actual[key], expected[key], differences)
        for key in ("lowerMeters", "upperMeters"):
            assert actual[key] == expected[key], (label, key, actual, expected)
        components = {item["component"]: item for item in actual["components"]}
        assert set(components) == {item["component"] for item in expected["components"]}, (expected, actual)
        for constituent in expected["components"]:
            key = constituent["component"]
            for field in ("massKilograms", "liquidMassKilograms"):
                compare_integral(label, f"component{key}.{field}", components[key][field], constituent[field], differences)
        errors.append(differences)
    return errors


def compare_integral(label, key, actual, expected, differences):
    # A relative bound accommodates independent clipping and summation in kinematic SI units.
    # An expected zero (e.g. solid iron or silicate) must stay zero.
    difference = actual - expected
    allowed = 5e-10 * abs(expected)
    assert abs(difference) <= allowed, (label, key, actual, expected, difference, allowed)
    differences[key] = difference


def check_shape(observations, original, updated):
    before, after = inventory(original), inventory(updated)
    check_kinetic(before, after, observations["zero"]["sample"]["mixingAmplitude"])
    assert before["componentMasses"].keys() == after["componentMasses"].keys()
    for key, mass in before["componentMasses"].items():
        close_inventory("motion", f"component {key} kg", after["componentMasses"][key], mass)
    for label, archive in (("zero", original), ("five", updated)):
        points = list(archived_points(archive))
        if label == "zero":
            check_initial(points, observations[label]["sample"]["surfaceRefinements"])
        observations[label]["geometry"] = check_projection(points, observations[label]["readings"])
        for reading in observations[label]["readings"].values():
            check_trace(reading, points)
    earlier, later = (observations[label]["globe"]["surfaceCrossingsMeters"] for label in ("zero", "five"))
    observations["surfaceDisplacementsMeters"] = [math.dist(start, end) for start, end in zip(earlier, later)]


def case(binary, engine, directory, archives, seed, refinement, amplitude, *, review=False):
    observations = {}
    with observe(binary, directory, review=review, required_tools=STORAGE_TOOLS, environment=archives.environment) as game:
        zero = start(game, seed=seed, refinement=refinement, mixing_amplitude=amplitude)
        assert zero["pointCount"] == zero["initialPointCount"], zero
        observations["zero"] = inspect(game, zero, "step-0")
        retain(game, archives, "zero", zero)

        five = advance(game, zero, CHECK_STEP, replay=True)
        frame, _, _ = capture(game, five, "step-5-retained-inspector")
        assert frame["neighborhoods"] == read_neighborhoods(game, five, frame["reading"]["positionMeters"]), frame
        before_visits = retain(game, archives, "five", five)
        observations["five"] = inspect(game, five, "step-5")
        current = game.call("game_get_state")
        zoomed = edit(game, current, sectionZoom=1.25)
        zoomed_frame, _, _ = capture(game, zoomed, "step-5-zoom")
        assert zoomed_frame["reading"] == observations["five"]["readings"]["near"], zoomed_frame
        assert zoomed_frame["neighborhoods"] == observations["five"]["neighborhoods"]["near"], zoomed_frame
        current = zoomed
        observations["vacuum"] = vacuum(game, current, observations["five"]["readings"]["near"])
        point = observations["vacuum"]["positionMeters"]
        # The surface gap is a vacuum at a point while a wide cube can still contain material.
        gap = read_neighborhood(game, current, point, HALF_WIDTHS[0])
        center = observations["vacuum"]["centerOfMassMeters"]
        distant = [origin + (value - origin) * 2 for origin, value in zip(center, point)]
        empty = read_neighborhood(game, current, distant, HALF_WIDTHS[1])
        assert empty["occupiedCubicMeters"] == 0, (distant, empty)
        observations["vacuumNeighborhoods"] = {"gap": gap, "outside": empty}
        original = archives.path("zero").read_bytes()
        updated = archives.path("five").read_bytes()
        tables = {name: material_tables(data) for name, data in (("zero", original), ("five", updated))}
        check_shape(observations, original, updated)
        components = original[tables["zero"]["componentOffset"]:tables["zero"]["gradientOffset"]]
        observations["zero"]["compositionSha256"] = hashlib.sha256(components).hexdigest()
        if amplitude:
            geometry = interface_positions(updated, five["initialPointCount"])
            observations["interface"] = read_interface(game, current, geometry)
        if five["pointCount"] > five["initialPointCount"]:
            position = detail_position(updated, five)
            observations["detail"] = inspect(game, current, "step-5-detail", near=position)
        compare("camera visits", before_visits, retain(game, archives, "after-visits", five))
    cpu_errors = {
        label: compare_cpu(engine, directory, label, state, observations[label])
        for label, state in (("zero", zero), ("five", five))
    }
    probes = []
    if "detail" in observations:
        cpu_errors["detail"] = compare_cpu(engine, directory, "detail", five, observations["detail"])
        probes.append(observations["detail"]["readings"]["near"]["point"])
    coverage = child_coverage(five, probes, require_if_split=True)
    return {"observations": observations, "tables": tables, "measurements": game.metrics,
            "cpuErrors": cpu_errors, "childQueryAndCpu": coverage}


def compare_controls(cases):
    # Compare compositions at rest and report the response at fixed XYZ.
    # The independent initial direction is tested in docs/motion-reference.md.
    comparisons = []
    for (first, first_case), (second, second_case) in combinations(cases.items(), 2):
        left, right = first_case["observations"], second_case["observations"]
        initial, other = left["zero"], right["zero"]
        if initial["sample"]["initialPointCount"] != other["sample"]["initialPointCount"]:
            continue
        unmixed = initial["sample"]["mixingAmplitude"] == other["sample"]["mixingAmplitude"] == 0
        if unmixed:
            assert initial["compositionSha256"] == other["compositionSha256"], (first, second)
        else:
            assert initial["compositionSha256"] != other["compositionSha256"], (first, second)
        for site in ("near", "far"):
            for field in ("positionMeters", "cornersMeters", "massKilograms"):
                assert initial["readings"][site][field] == other["readings"][site][field], (first, second, site, field)
            acceleration = math.dist(initial["readings"][site][RESULTANT], other["readings"][site][RESULTANT])
            velocity = math.dist(left["five"]["readings"][site][VELOCITY], right["five"]["readings"][site][VELOCITY])
            if unmixed:
                assert acceleration == velocity == 0, (first, second, site, acceleration, velocity)
            comparisons.append({
                "cases": [first, second], "site": site,
                "initialAccelerationDifferenceMetersPerSecondSquared": acceleration,
                "finalVelocityDifferenceMetersPerSecond": velocity,
            })
    return comparisons


def main():
    if not __debug__ or sys.platform != "darwin":
        raise SystemExit("Use macOS Python without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / ".out/app/derivean")
    parser.add_argument("--engine", type=Path, default=ROOT / ".out/engine/derivean-engine-tests")
    parser.add_argument("--revision", required=True, help="commit used to build both binaries")
    parser.add_argument("--review", action="store_true", help="wait for PNG inspection before reading each startup state")
    parser.add_argument("--seed", type=int, choices=(42, 43), action="append", help="repeat to select seeds")
    parser.add_argument("--volumes", type=int, choices=tuple(REFINEMENTS), action="append", help="repeat to select grids")
    parser.add_argument("--mixing-amplitude", type=float, choices=(0, 0.01), action="append", help="default covers both")
    parser.add_argument("--require-child", action="store_true", help="require a child query and CPU comparison in each selected case")
    options = parser.parse_args()
    binary, engine = (path.resolve(strict=True) for path in (options.binary, options.engine))
    revision = subprocess.check_output(
        ["git", "rev-parse", "--verify", f"{options.revision}^{{commit}}"], cwd=ROOT, text=True
    ).strip()
    report = {
        "revision": revision, "gameSha256": digest(binary), "engineSha256": digest(engine), "platform": platform.platform(),
    }
    OUTPUT.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="adaptive-", dir=OUTPUT))
    print(directory, flush=True)
    write_report(directory, "build.json", report)
    report["cases"] = {}
    seeds = tuple(dict.fromkeys(options.seed or (42, 43)))
    with tempfile.TemporaryDirectory(prefix="profiles-", dir=directory) as home:
        for amplitude in dict.fromkeys(options.mixing_amplitude or (0.01, 0)):
            for seed in seeds if options.seed or amplitude else seeds[:1]:
                for volumes in dict.fromkeys(options.volumes or REFINEMENTS):
                    label = f"{seed}-{volumes}-{amplitude:g}"
                    result = case(binary, engine, directory / label, Archives(Path(home) / label),
                                  seed, REFINEMENTS[volumes], amplitude, review=options.review)
                    report["cases"][label] = result
                    write_report(directory / label, "results.json", result)
                    print(f"Verified readings for {label}, child query and CPU {result['childQueryAndCpu']}", flush=True)
    report["controls"] = compare_controls(report["cases"])
    write_report(directory, "results.json", report)
    if options.require_child:
        missing = [label for label, item in report["cases"].items() if item["childQueryAndCpu"]["status"] != "covered"]
        if missing:
            raise SystemExit(f"No appended child with an independent CPU comparison for {missing}")


if __name__ == "__main__":
    main()
