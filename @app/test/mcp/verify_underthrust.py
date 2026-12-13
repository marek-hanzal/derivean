"""Follow a shallow underthrust through a split game step, a cold restart and a direct CLI history."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import math
from pathlib import Path
import tempfile
import time

from mcp_client import discover, open_game
from plate_motion import verify_contact
from relief_columns import COUNTS_PER_KILOGRAM, counts, stocks, verify_column
from underthrust_section import station_sites, verify_points, verify_section
from verify_checkpoint_mcp import compare, save
from verify_faults import GENERATION_SECONDS, cell_site, query, seconds
from verify_planet_material_mcp import COOLING_DEPTH_METERS, signed_count
from verify_relief import verify_magma
from verify_thermal_evolution import verify_thermal_budget
from verify_voxel_journey import OPTIONS, observe

DEPTHS = (COOLING_DEPTH_METERS, 200_000)
CONTACT_FIELDS = ("hostCellIndex", "hostSide", "sourceCellIndex")


def opening_seconds(target):
    # Integration and continuation in docs/architecture.md. At an exact boundary the reported
    # transfer belongs to the preceding interval, including at a change of step size.
    previous = target - 1
    exponent = previous.bit_length() - 1 - (8 if previous < 2**32 else 4)
    interval = 1 << min(48, max(20, exponent))
    return previous - previous % interval


def read_columns(client, state, indices):
    verify_thermal_budget(state["thermalBudget"])
    return {index: tuple(observe(client, state, cell_site(index, depth)) for depth in DEPTHS) for index in indices}


def incoming(cell):
    hosted = {}
    for body in cell["volume"].get("underthrusts", ()):
        if body["hostCellIndex"] != cell["cellIndex"]:
            continue
        side = body["hostSide"]
        assert 0 <= side < 4 and side not in hosted, (cell["cellIndex"], side)
        assert body["sourceCellIndex"] == cell["neighbors"][side]["cellIndex"], body["sourceCellIndex"]
        hosted[side] = body
    return hosted


def verify_entry(body, flow):
    transfer = body["transfer"]
    side = body["hostSide"]
    site = body["hostCellIndex"], side, flow["start"]
    assert all(transfer[field] == body[field] for field in CONTACT_FIELDS), site
    assert transfer["start"] == flow["start"] and transfer["durationSeconds"] == flow["durationSeconds"], site
    assert transfer["massFractionBits"] == 50 and transfer["energyFractionBits"] == 32, site
    mass, heat = (signed_count(transfer[field]) for field in ("massCounts", "energyCounts"))
    # Use the actual upper face including circulation and counterflow heat. The marked
    # part consumes a fraction of that one accepted transfer, rounded once to nearest even.
    accepted = -signed_count(flow["outwardMassCounts"][side])
    energy = -signed_count(flow["outwardAdvectedEnergyCounts"][side])
    assert 0 < mass <= accepted and 0 < heat <= energy, (site, mass, accepted, heat, energy)
    expected = round(Fraction(mass * energy, accepted))
    assert heat == expected, (site, heat, expected, "energy counts")
    assert transfer["massKilograms"] == mass / COUNTS_PER_KILOGRAM and transfer["energyJoules"] == heat / 2**32, site
    return mass


def verify_subsets(opening, closing):
    before, after = incoming(opening[0]), incoming(closing[0])
    cell = closing[0]
    flow = cell["volume"]["mantleFlow"]
    # Held liquid is outside ordinary transport and carries no buried contact.
    magma = cell["volume"]["magma"]
    held = signed_count(magma["opening"]["byCell"]["held"]["massCounts"])
    original = stocks(opening)[0] - held
    assert 0 < original and held >= 0
    current = stocks(closing)[0]
    specific_energy = cell["volume"]["materialProfile"]["specificInternalEnergyJoulesPerKilogram"]
    # Incoming magma cannot undo a withdrawal from the opening host. Restore the
    # ordinary outward transfer on its inward face before selecting outflows.
    outward = counts(flow, "outwardMassCounts")
    outward[4] += signed_count(cell["volume"]["relief"]["change"]["magmaMassGainCounts"])
    remaining = original - sum(max(0, value) for value in outward)
    assert 0 <= remaining <= original, (original, remaining)
    # Withdraw old material before assigning any new origin. Rounding cumulative shares
    # in face order leaves the unmarked remainder in the same host stock.
    marked = retained = total = 0
    for side in range(4):
        if side in before:
            marked += signed_count(before[side]["massCounts"])
        cumulative = round(Fraction(remaining * marked, original))
        expected = cumulative - retained
        retained = cumulative
        body = after.get(side)
        if body and "transfer" in body:
            expected += verify_entry(body, flow)
        actual = signed_count(body["massCounts"]) if body else 0
        site = cell["cellIndex"], side, cell["observedClock"]
        assert actual == expected, (site, actual, expected, "marked mass counts")
        if body:
            assert actual > 0 and body["massFractionBits"] == 50, site
            assert body["massKilograms"] == actual / COUNTS_PER_KILOGRAM, site
            assert body["hostMassKilograms"] == current / COUNTS_PER_KILOGRAM, site
            assert body["specificEnergyJoulesPerKilogram"] == specific_energy, site
        total += actual
    held = signed_count(magma["byCell"]["held"]["massCounts"])
    assert 0 <= held <= current - total, (cell["cellIndex"], held, total, current, "mass counts")
    return total


def verify_pair(host, source):
    first, other = host[0], source[0]
    site = first["seed"], first["observedClock"], first["cellIndex"], other["cellIndex"]
    side, = (position for position, neighbor in enumerate(first["neighbors"])
             if neighbor["cellIndex"] == other["cellIndex"])
    opposite, = (position for position, neighbor in enumerate(other["neighbors"])
                 if neighbor["cellIndex"] == first["cellIndex"])
    body = incoming(first).get(side)
    assert body and "transfer" in body, (site, "expected active entry", list(incoming(first)))
    assert other["volume"]["underthrusts"].count(body) == 1, (site, "source profile")
    verify_contact(first, side, other)
    for position, field in enumerate(("outwardSurfaceMassCounts", "outwardBasalMassCounts")):
        receiving = host[position]["volume"]["mantleFlow"]
        donating = source[position]["volume"]["mantleFlow"]
        for quantity in (field, "outwardMassCounts", "outwardAdvectedEnergyCounts"):
            received = -signed_count(receiving[quantity][side])
            sent = signed_count(donating[quantity][opposite])
            assert received == sent, (site, quantity, position, received, sent)
        for flow in (receiving, donating):
            assert signed_count(flow["advectedEnergyGainCounts"]) == -sum(counts(flow, "outwardAdvectedEnergyCounts"))
    force = body["normalForceNewtons"]
    assert 0 < force < math.inf, (site, force, "N")
    # SI Brochure, table 4. Opposite loads act over different reference areas.
    for name, column, load in (("host", host, force), ("source", source, -force)):
        cell = column[0]
        assert body[name + "PressurePascals"] == load / cell["areaSquareMeters"], (site, name, load)
        assert body[name + "HeightMeters"] == cell["surfaceHeightMeters"], (site, name)
        assert body[name + "MassKilograms"] == stocks(column)[0] / COUNTS_PER_KILOGRAM, (site, name)
    transfer = body["transfer"]
    interface = first["volume"]["plates"]["interfaces"][side]
    duration = transfer["durationSeconds"]
    assert transfer["shorteningMeters"] == -interface["separationMetersPerSecond"] * duration > 0, site
    assert transfer["slidingMeters"] == interface["slidingMetersPerSecond"] * duration, site
    density = "densityKilogramsPerCubicMeter"
    contrast = other["volume"]["mantleFlow"][density] - first["volume"]["mantleFlow"][density]
    assert transfer["densityContrastKilogramsPerCubicMeter"] == contrast > 0, site
    for field in ("failureDepthMeters", "compressionPascals", "bendingResistanceNewtonsPerMeter"):
        assert 0 < transfer[field] < math.inf, (site, field, transfer[field])
    verify_section(first, other, body)
    return body


def compare_direct(cell, expected):
    # Independent histories have different tick counts and last insolation request windows.
    site = cell["cellIndex"], cell["observedClock"], cell["volume"]["depthMeters"]
    assert seconds(expected["observedClock"]) == seconds(cell["observedClock"]), site
    for field in ("seed", "cellIndex", "totalCellCount", "areaSquareMeters", "thermalBudget", "volume"):
        assert cell[field] == expected[field], (site, field, "CLI mismatch")


def verify_underthrust(arguments, directory):
    saved, direct = directory / "game.world", directory / "direct.world"
    indices = arguments.host, arguments.source
    target = arguments.seconds
    anchor = opening_seconds(target)
    game = arguments.game.resolve()
    simulation = arguments.simulation.resolve()
    with (open_game(game, "--generation-inspector", "--seed", arguments.seed, "--save-checkpoint", saved) as client,
          ThreadPoolExecutor(1) as worker):
        discover(client)
        initial = client.call("game_get_state")
        assert initial["seed"] == arguments.seed and seconds(initial["elapsedClock"]) == 0 and not initial["running"]
        origin = read_columns(client, initial, indices)
        assert all("underthrusts" not in column[0]["volume"] for column in origin.values())
        neighbors = origin[arguments.host][0]["neighbors"]
        assert arguments.source in [neighbor["cellIndex"] for neighbor in neighbors], indices
        reference = worker.submit(query, simulation, cell_site(arguments.host, DEPTHS[0]), "--seed", arguments.seed,
                                  "--at", f"{target}s", "--save-checkpoint", direct)
        opening = read_columns(client, client.step(anchor), indices) if anchor else origin
        half = (target - anchor) / 2
        # Both observations must debit the original physical opening, even after the
        # first one has already published tentative mass, energy and portions.
        for instant in (anchor + Fraction(half), target):
            state = client.step(half)
            assert state["worldRunIdentifier"] == initial["worldRunIdentifier"]
            assert seconds(state["elapsedClock"]) == instant, (state["elapsedClock"], instant)
            closing = read_columns(client, state, indices)
            totals = {}
            for index in indices:
                verify_magma(closing[index], opening[index])
                verify_column(closing[index], origin[index], anchor, opening[index])
                totals[index] = verify_subsets(opening[index], closing[index])
        host, source = (closing[index] for index in indices)
        body = verify_pair(host, source)
        rays = station_sites(body)
        samples = [observe(client, state, ray) for ray in rays]
        verify_points(host[0], body, samples)
        save(client, state)
        expected, = reference.result()
        compare_direct(host[0], expected)

    with open_game(game, "--generation-inspector", "--load-checkpoint", saved, "--resident-blocks", "1") as client:
        discover(client)
        restored = client.call("game_get_state")
        compare(state, restored)
        assert not restored["running"] and restored["checkpoint"]["residentLimit"] == 1
        assert read_columns(client, restored, indices) == closing, "Column changed on cold restart"
        for ray, original in zip(rays, samples, strict=True):
            assert observe(client, restored, ray) == original, (ray, "Station changed on cold restart")

    # Read the other three stocks and four ray probes from the independent CLI archive at
    # its own confirmed time. Omitting --at makes these pure reads, including the private cut.
    readings = [(cell_site(cell["cellIndex"], cell["volume"]["depthMeters"]), cell)
                for cell in (host[1], *source)]
    readings.extend(zip(rays, samples, strict=True))
    for site, cell in readings:
        cuts = [item for key in ("horizontalRefinements", "depthRefinements") if key in site
                for item in (OPTIONS[key], str(site[key]))]
        expected, = query(simulation, site, "--load-checkpoint", direct, *cuts)
        compare_direct(cell, expected)
    middle = rays[1]
    print(f"Seed {arguments.seed}, {arguments.source} → {arguments.host}, {target} s, station 8 at "
          f"{middle['latitudeDegrees']}°, {middle['longitudeDegrees']}°, {middle['depthMeters']} m depth")
    print(f"Body {body['massKilograms']:.9g} kg, all hosted {totals[arguments.host] / COUNTS_PER_KILOGRAM:.9g} kg "
          f"of {body['hostMassKilograms']:.9g} kg, reach {body['reachMeters']:.9g} m, "
          f"transfer {body['transfer']['massKilograms']:.9g} kg and {body['transfer']['energyJoules']:.9g} J")
    print(f"Source {body['sourcePressurePascals']:.9g} Pa, host {body['hostPressurePascals']:.9g} Pa. "
          f"{1 + len(readings)} CLI probes agree with the split step and cold restart.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("game", type=Path)
    parser.add_argument("simulation", type=Path)
    parser.add_argument("--seed", default="47")
    parser.add_argument("--host", type=int, default=9770)
    parser.add_argument("--source", type=int, default=9812)
    parser.add_argument("--seconds", type=int, default=2**53, help="Absolute generation time in whole seconds")
    arguments = parser.parse_args()
    if not 0 < arguments.seconds <= GENERATION_SECONDS:
        parser.error(f"--seconds must be in [1, {GENERATION_SECONDS}]")
    start = time.monotonic()
    output = Path(".out").resolve()
    output.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output) as temporary:
        verify_underthrust(arguments, Path(temporary))
    print(f"Underthrust verification passed in {time.monotonic() - start:.2f} s")
