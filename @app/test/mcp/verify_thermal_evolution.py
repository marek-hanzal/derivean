"""Verify interval transfers, stock identities and cooling on a moving silicate surface."""

import math

from verify_planet_material_mcp import (BOTTOM_SILICATE_PLANE, DENSITY, DEVIATION_FIELD, MAXIMUM_HEIGHT_METERS,
                                        TOP_SILICATE_PLANE, balance_counts, sector_volume, signed_count,
                                        verify_hydrostatics, verify_material_profile, verify_voxel_material)
from verify_silicate_strength import verify_strength

ORIGIN = {"epochSeconds": 0, "localSeconds": 0}


def verify_thermal_budget(budget):
    # Transport redistributes stock energy internally. The net input still has only three external terms.
    exact = budget["exact"]
    assert exact["fractionBits"] == 32

    def counts(field):
        value = exact[field]
        assert 0 <= value["fractionalCounts"] < 2**32
        return (signed_count(value["wholeJoules"]) << 32) + value["fractionalCounts"]

    expected = counts("absorbedSolar") - counts("emitted") + counts("radiogenic")
    assert counts("netInput") == expected, (counts("netInput"), expected, "energy counts")


def verify_surface_gain(area, opening, closing, gain):
    """Compare the exact count change with the volume swept by the moving boundary."""
    assert abs(opening) <= MAXIMUM_HEIGHT_METERS, opening
    if gain == 0:
        assert opening == closing, (opening, closing, "m without a mass change")
    expected = sector_volume(area, opening, closing) * DENSITY["silicate"]
    # The two binary64 heights can round to the same value for a tiny live transfer.
    # Allow roundoff in both inversions and in the independent analytic density.
    tolerance = 32 * math.ulp(max(abs(opening), abs(closing))) * area * DENSITY["silicate"]
    actual = gain / 2**50
    assert math.isclose(actual, expected, rel_tol=1e-11, abs_tol=tolerance), (
        opening, closing, actual, expected, "kg", tolerance, "kg absolute or 1e-11 relative")


def verify_mantle_flow(cell):
    volume = cell["volume"]
    profile = volume["materialProfile"]
    address = volume["address"]
    clock = cell["observedClock"]
    if clock == ORIGIN or "silicate" not in profile or address["horizontalLevel"] or address["depthLevel"]:
        assert volume.get("mantleFlow") is None, (address, clock)
        return
    flow = volume["mantleFlow"]
    start = flow["start"]
    duration = math.fsum((clock["epochSeconds"], -start["epochSeconds"],
                          clock["localSeconds"], -start["localSeconds"]))
    assert flow["durationSeconds"] == duration > 0, (start, clock, duration, flow["durationSeconds"])
    assert flow["resolvedTransportApplied"] is True
    assert math.isfinite(flow["radialMetersPerSecond"]) and math.isfinite(flow["speedMetersPerSecond"])
    rates = flow["outwardVolumeRateCubicMetersPerSecond"]
    assert len(rates) == 6 and all(map(math.isfinite, rates))
    assert flow["fractionBits"] == 32
    for field in ("upperMixingHeat", "mixingHeatGain"):
        assert flow[field + "Joules"] == signed_count(flow[field + "Counts"]) / 2**32

    gain = signed_count(flow["massGainCounts"])
    outward = list(map(signed_count, flow["outwardMassCounts"]))
    surface = list(map(signed_count, flow["outwardSurfaceMassCounts"]))
    assert len(outward) == 6 and len(surface) == 4
    assert flow["massGainKilograms"] == gain / 2**50
    assert flow["outwardMassKilograms"] == [count / 2**50 for count in outward]
    # The circulation closes exactly. The free surface is already included in the lateral faces.
    assert gain == -sum(outward) == -sum(surface), (address, gain, outward, surface)
    plane = profile["ownerAddress"]["root"][2]
    assert BOTTOM_SILICATE_PLANE <= plane <= TOP_SILICATE_PLANE
    opening = flow["openingHeightMeters"]
    assert abs(opening) <= MAXIMUM_HEIGHT_METERS
    if plane == TOP_SILICATE_PLANE:
        assert outward[5] == 0 and signed_count(flow["upperMixingHeatCounts"]) == 0
        if start == ORIGIN:
            assert opening == 0
        verify_surface_gain(cell["areaSquareMeters"], opening, volume["surfaceHeightMeters"], gain)
    else:
        assert not any(surface) and gain == 0, (plane, surface, gain)
        if plane == BOTTOM_SILICATE_PLANE:
            assert outward[4] == 0


def verify_cell_profiles(cell, depth, probe=None):
    volume = cell["volume"]
    assert volume["depthMeters"] == depth, (volume["depthMeters"], depth)
    verify_material_profile(volume, cell["areaSquareMeters"], initial=cell["observedClock"] == ORIGIN)
    verify_hydrostatics(volume["hydrostatics"], depth)
    verify_strength(volume, probe)
    verify_mantle_flow(cell)
    # The CLI exposes the column height inside the volume. MCP also publishes it in cell summaries.
    if "worldRunIdentifier" in cell:
        assert cell["surfaceHeightMeters"] == volume["surfaceHeightMeters"]
    if probe is not None:
        assert probe["volumeDepthMeters"] == depth
        assert probe["surfaceHeightMeters"] == volume["surfaceHeightMeters"]
        assert probe["materialProfile"] == volume["materialProfile"]
        assert probe["hydrostatics"] == volume["hydrostatics"]
    voxel = volume["voxel"]
    verify_voxel_material(voxel)
    for portion in volume["materialProfile"]["portions"]:
        stock, = (item for item in voxel["ownerStocks"] if item["identifier"] == portion["identifier"])
        assert all(stock[field] == value for field, value in portion.items() if field != "structure")


def verify_stock_change(before, after):
    """Check mass across snapshots, including two partial steps recomputed from one opening."""
    first, last = (cell["volume"] for cell in (before, after))
    initial, current = (volume["materialProfile"] for volume in (first, last))
    if not initial["portions"] or not current["portions"]:
        return
    original, final = (balance_counts(profile["portions"][0])[0] for profile in (initial, current))
    if "silicate" not in current or current["ownerAddress"]["root"][2] != TOP_SILICATE_PLANE:
        assert original == final, (current["ownerAddress"], original, final, "mass counts")
        return
    verify_surface_gain(after["areaSquareMeters"], first["surfaceHeightMeters"], last["surfaceHeightMeters"],
                        final - original)
    if last.get("mantleFlow") is None:
        return
    flow = last["mantleFlow"]
    gain = signed_count(flow["massGainCounts"])
    if flow["start"] == before["observedClock"]:
        assert flow["openingHeightMeters"] == first["surfaceHeightMeters"]
        assert final - original == gain, (original, final, gain, "mass counts")
    elif first.get("mantleFlow") and first["mantleFlow"]["start"] == flow["start"]:
        previous = first["mantleFlow"]
        assert flow["openingHeightMeters"] == previous["openingHeightMeters"]
        assert final - original == gain - signed_count(previous["massGainCounts"])


def verify_inventory_evolution(before, after):
    """Keep immutable geometry, metal energy and every nonsurface mass bit across snapshots."""
    assert before["cellIndex"] == after["cellIndex"] and before["areaSquareMeters"] == after["areaSquareMeters"]
    verify_stock_change(before, after)
    first, last = (cell["volume"] for cell in (before, after))
    depth = first["depthMeters"]
    thermal_fields = {
        "temperatureKelvin", "meltMassFraction", DEVIATION_FIELD,
        "specificInternalEnergyJoulesPerKilogram", "ownerSpecificInternalEnergyJoulesPerKilogram",
        "centerSpecificInternalEnergyJoulesPerKilogram", "minimumSpecificInternalEnergyJoulesPerKilogram",
        "maximumSpecificInternalEnergyJoulesPerKilogram", "projectedInternalEnergyJoules",
    }

    def fixed(value):
        if isinstance(value, list):
            return [fixed(item) for item in value]
        if not isinstance(value, dict):
            return value
        if value.get("material") == "silicate" and "exactBalance" in value:
            mass, _, *momentum = balance_counts(value)
            if value["originAddress"]["root"][2] == TOP_SILICATE_PLANE:
                return dict(value, exactBalance=momentum, massKilograms=None, componentMassesKilograms=None,
                            binary64MassStepKilograms=None, internalEnergyJoules=None)
            return dict(value, exactBalance=(mass, *momentum), internalEnergyJoules=None)
        return {key: None if key in thermal_fields else fixed(item) for key, item in value.items()}

    # The grid intersection stays fixed. Material shares and contacts can move through the metric cube.
    crosses = first["materialProfile"]["state"] != last["materialProfile"]["state"]
    reach = math.sqrt(3) * first["voxel"]["edgeMeters"] / 2
    columns = {(part["address"]["block"], *part["address"]["root"][:2]) for part in first["voxel"]["parts"]}
    touches_surface = crosses or any(abs(depth + volume["surfaceHeightMeters"]) <= reach for volume in (first, last))
    if len(columns) > 1 and abs(depth) <= MAXIMUM_HEIGHT_METERS + reach:
        # A rotated seam probe can touch a second column whose height differs from the central ray.
        touches_surface = True

    def stable(volume):
        changing = ("mantleFlow", "surfaceHeightMeters", "silicateStrength", "shellThicknessMeters", "faults", "plates")
        result = {key: value for key, value in volume.items() if key not in changing}
        profile = result["materialProfile"].copy()
        voxel = result["voxel"].copy()
        if crosses:
            profile = {"accounting": profile["accounting"]}
            del voxel["centerMaterial"]
        elif profile["ownerAddress"]["block"] != 6 and profile["ownerAddress"]["root"][2] >= TOP_SILICATE_PLANE:
            del profile["ownerVolumeCubicMeters"], profile["densityKilogramsPerCubicMeter"]
        if touches_surface:
            for field in ("shares", "contacts", "components"):
                del voxel[field]
            # An exposed or buried portion can enter or leave the cube, but retained owners keep their identity.
            other = last if volume is first else first
            retained = {stock["identifier"] for stock in other["voxel"]["ownerStocks"]}
            voxel["ownerStocks"] = [stock for stock in voxel["ownerStocks"] if stock["identifier"] in retained]
        else:
            # Even a fixed cube can straddle the lower face of the variable-mass surface owner.
            voxel["shares"] = [dict(share, projectedMassKilograms=None)
                               if share["owners"] and share["owners"][0]["name"] == "silicate"
                               and share["owners"][0]["volume"]["root"][2] == TOP_SILICATE_PLANE else share
                               for share in voxel["shares"]]
        return fixed(dict(result, materialProfile=profile, voxel=voxel))

    previous, current = stable(first), stable(last)
    if not touches_surface:
        # The clipping planes of a moving sector can change the last bits of
        # a fully occupied cube. Allow a few rounding steps only in the
        # integrated share measures. Grid parts, contacts and stocks stay exact.
        def compare_measure(left, right, field):
            def check(original, final):
                tolerance = 8 * max(math.ulp(original), math.ulp(final))
                assert math.isfinite(final) and abs(original - final) <= tolerance, (
                    field, depth, original, final, tolerance)

            if isinstance(left[field], list):
                for pair in zip(left[field], right[field], strict=True):
                    check(*pair)
            else:
                check(left[field], right[field])
            right[field] = left[field]

        original, final = previous["voxel"], current["voxel"]
        for left, right in zip(original["components"], final["components"], strict=True):
            compare_measure(left, right, "boundarySquareMeters")
        for left, right in zip(original["shares"], final["shares"], strict=True):
            compare_measure(left, right, "volumeCubicMeters")
            compare_measure(left, right, "volumeFraction")
            if "frame" in left and "frame" in right:
                compare_measure(left["frame"], right["frame"], "localVolumeFraction")
    assert previous == current, ("Material identity, fixed mass, metal energy or geometry changed", depth)


def verify_surface_cooling(before, after):
    """Cooling must reduce energy per kilogram even when the owner gains or loses mass."""
    verify_inventory_evolution(before, after)
    initial, current = (cell["volume"]["materialProfile"] for cell in (before, after))
    (initial_mass, initial_energy), (mass, energy) = (balance_counts(profile["portions"][0])[:2]
                                                     for profile in (initial, current))
    assert energy * initial_mass < initial_energy * mass, (initial_energy, initial_mass, energy, mass)
    hot, cold = (profile["silicate"]["temperatureKelvin"] for profile in (initial, current))
    assert cold < hot, (before["volume"]["depthMeters"], hot, cold, "expected cooling in K")
