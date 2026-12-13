"""Check confirmed stocks, hydrostatic reference, point probes and metric voxel projections."""

import math
import sys

RADIUS_METERS = 6_371_000
CORE_RADIUS_METERS = 3_480_000
CORE_DEPTH_METERS = RADIUS_METERS - CORE_RADIUS_METERS
SHELL_DEPTH_METERS = RADIUS_METERS / 4
SILICATE_CUTS_METERS = (SHELL_DEPTH_METERS, RADIUS_METERS / 16, RADIUS_METERS / 64)
PARTIAL_MELT_DEPTH_METERS = 1_400_000
OUTER_RADIUS_METERS = 1.25 * RADIUS_METERS
PLANET_MASS_KILOGRAMS = 5.9722e24
# Nominal SI value from CODATA 2022 (docs/credits.md), independent of the sampled gravity.
GRAVITATIONAL_CONSTANT = 6.67430e-11
# Independent analytic shell volumes, including the Cartesian center in the inner sphere.
DENSITY = {
    "metal": 0.325 * PLANET_MASS_KILOGRAMS / (4 * math.pi * CORE_RADIUS_METERS**3 / 3),
    "silicate": 0.675 * PLANET_MASS_KILOGRAMS / (4 * math.pi * (RADIUS_METERS**3 - CORE_RADIUS_METERS**3) / 3),
}
REFERENCE_ENERGY = {"metal": 4_500_000, "silicate": 4_000_000}
DEVIATION_FIELD = "specificEnergyDeviationJoulesPerKilogram"
MATERIAL_LAYERS = ("material", "density", "specific-internal-energy", "energy-deviation", "temperature", "melt-fraction")
PROFILE_LAYERS = (*MATERIAL_LAYERS, "gravity", "pressure")

MANTLE_LAYERS = ("mantle-flow", "mixing-heat")


def verify_mantle_availability(client, state, *, initial):
    for depth in ((750,) if initial else (0, -0.125, CORE_DEPTH_METERS + 0.125)):
        for layer in MANTLE_LAYERS:
            client.call("game_set_view", {"layer": layer, "depthMeters": depth, "grid": False}, expect_error=True)
        volume = client.call("game_get_planet_cell", {"cellIndex": 42, "depthMeters": depth})["volume"]
        assert volume.get("mantleFlow") is None
    assert client.call("game_get_state")["view"] == state["view"]
    if not initial:
        for depth in (750, PARTIAL_MELT_DEPTH_METERS, CORE_DEPTH_METERS):
            cell = client.call("game_get_planet_cell", {"cellIndex": 42, "depthMeters": depth})
            flow = cell["volume"]["mantleFlow"]
            assert flow["durationSeconds"] > 0 and math.isfinite(flow["mixingHeatGainJoules"])
            assert math.isfinite(flow["radialMetersPerSecond"]) and math.isfinite(flow["speedMetersPerSecond"])
            assert cell["observedClock"] == state["elapsedClock"]
            for field in ("snapshotRevision", "worldRunIdentifier"):
                assert cell[field] == state[field]


def map_frames():
    yield from ({"layer": layer, "depthMeters": depth} for layer in PROFILE_LAYERS
                for depth in (0.125, RADIUS_METERS, PARTIAL_MELT_DEPTH_METERS, -0.125))
    for layer in MANTLE_LAYERS:
        yield {"projection": "globe", "layer": layer, "depthMeters": 750}
        yield {"projection": "flat", "layer": layer, "depthMeters": PARTIAL_MELT_DEPTH_METERS}


def require_match(quantity, actual, expected):
    # Allow roundoff from integrating the grid and summing projected binary64 amounts.
    assert type(actual) in (int, float) and math.isclose(actual, expected, rel_tol=1e-11), (
        quantity, actual, expected, "relative tolerance 1e-11")


def reference_radius(depth_meters):
    # Compare radii after conversion to binary64 metres, as specified by the spatial query contract.
    radius = RADIUS_METERS - depth_meters
    for cut in (CORE_DEPTH_METERS, *SILICATE_CUTS_METERS, 0):
        boundary = RADIUS_METERS - cut
        if abs(boundary - radius) <= 16 * sys.float_info.epsilon * OUTER_RADIUS_METERS:
            return boundary
    return radius


def verify_hydrostatics(sample, depth):
    radius = reference_radius(depth)
    # Superpose a silicate sphere and the excess density of the metal core.
    # This two-material solution is independent of the grid's subdivision of the mantle.
    silicate_factor = 4 * math.pi * DENSITY["silicate"] / 3
    metal_factor = 4 * math.pi * DENSITY["metal"] / 3
    excess_factor = metal_factor - silicate_factor
    mass = (silicate_factor * min(radius, RADIUS_METERS)**3
            + excess_factor * min(radius, CORE_RADIUS_METERS)**3)
    gravity = GRAVITATIONAL_CONSTANT * mass / radius**2 if radius else 0
    pressure = density = 0
    if radius < RADIUS_METERS:
        density = DENSITY["silicate"]
        # Average gravity over [inner, R] uses mean(r) = (inner + R)/2 and mean(1/r²) = 1/(inner R).
        # Multiply by the thickness directly to retain nanometre-scale overburden.
        inner = max(radius, CORE_RADIUS_METERS)
        mean_gravity = GRAVITATIONAL_CONSTANT * (silicate_factor * (inner + RADIUS_METERS) / 2
                                                + excess_factor * CORE_RADIUS_METERS**3 / (inner * RADIUS_METERS))
        pressure = density * (RADIUS_METERS - inner) * mean_gravity
        if radius < CORE_RADIUS_METERS:
            density = DENSITY["metal"]
            mean_gravity = GRAVITATIONAL_CONSTANT * metal_factor * (radius + CORE_RADIUS_METERS) / 2
            pressure += density * (CORE_RADIUS_METERS - radius) * mean_gravity

    expected = {"enclosedMassKilograms": mass, "gravityMetersPerSecondSquared": gravity,
                "pressurePascals": pressure, "referenceDensityKilogramsPerCubicMeter": density}
    assert sample.keys() == expected.keys(), (depth, sample)
    for field, value in expected.items():
        require_match(f"{field} at depth {depth} m", sample[field], value)


def balance_counts(stock):
    # Balance v2 stores five signed 128-bit words.
    version, payload = stock["exactBalance"].split(":")
    assert version == "2" and len(payload) == 160
    return tuple(int.from_bytes(bytes.fromhex(payload[start:start + 32]), "big", signed=True)
                 for start in range(0, 160, 32))


def verify_stock(stock, *, initial=False):
    mass_count, energy_count, *momentum = balance_counts(stock)
    assert mass_count > 0 and energy_count > 0 and momentum == stock["momentumKilogramMetersPerSecond"] == [0, 0, 0]
    material = stock["material"]
    if initial or material == "metal":
        # The initial perturbation bound applies to the isolated metal throughout the run.
        # Express 2^-32 J counts in units of 2^-50 J before comparing the exact ratio.
        difference = (energy_count << 18) - REFERENCE_ENERGY[material] * mass_count
        assert abs(difference) <= 131_072 * mass_count, (material, difference / mass_count, "outside ±131072 J/kg")
    mass = mass_count / 2**50
    energy = energy_count / 2**32
    assert stock["massKilograms"] == mass and stock["internalEnergyJoules"] == energy
    assert stock["componentMassesKilograms"] == {material: mass}
    # Divide the integer counts first to round specific energy only once.
    return (energy_count << 18) / mass_count


def verify_silicate(reading, energy, depth):
    assert reading.keys() == {"temperatureKelvin", "meltMassFraction", "solidusKelvin", "liquidusKelvin"}, reading
    assert all(type(value) in (int, float) and math.isfinite(value) for value in reading.values()), (depth, reading)
    temperature = reading["temperatureKelvin"]
    fraction = reading["meltMassFraction"]
    solidus = reading["solidusKelvin"]
    liquidus = reading["liquidusKelvin"]
    assert temperature > 0 and 0 < solidus < liquidus and 0 <= fraction <= 1, (depth, reading)
    # These probes contain one silicate portion. An aggregate need not obey the single-portion phase law.
    require_match(f"silicate energy at {depth} m (J/kg)", 1000 * temperature + 400_000 * fraction, energy)
    expected = min(1, max(0, (temperature - solidus) / (liquidus - solidus)))
    # Subtracting nearly equal temperatures near the solidus can lose relative precision in the fraction.
    assert math.isclose(fraction, expected, rel_tol=0, abs_tol=64 * sys.float_info.epsilon), (
        depth, fraction, expected, reading)


def verify_material_profile(volume, *, initial=False):
    radius = reference_radius(volume["depthMeters"])
    assert volume["planetRadiusMeters"] == RADIUS_METERS
    assert volume["outerBoundaryRadiusMeters"] == OUTER_RADIUS_METERS
    profile = volume["materialProfile"]
    address = volume["address"]
    owner = profile["ownerAddress"]
    assert owner == dict(address, horizontalLevel=0, depthLevel=0, offset=[0, 0, 0])
    if owner == address:
        assert profile["scope"] == "volume" and profile["ownerVolumeCubicMeters"] == volume["volumeCubicMeters"]
    else:
        assert profile["scope"] == "containing-volume"
        assert profile["ownerVolumeCubicMeters"] > volume["volumeCubicMeters"]
    voxel = volume["voxel"]
    center = voxel["centerMaterial"]
    if radius >= RADIUS_METERS:
        assert profile["state"] == "empty" and profile["portions"] == []
        assert profile["densityKilogramsPerCubicMeter"] == 0
        assert DEVIATION_FIELD not in profile and "silicate" not in profile
        assert "specificInternalEnergyJoulesPerKilogram" not in profile
        assert "ownerSpecificInternalEnergyJoulesPerKilogram" not in profile
        assert not center["owners"] and voxel["centerSpecificInternalEnergyJoulesPerKilogram"] is None
        assert center["state"] == "empty"
        return

    # At a cut the outward interval owns the exact point.
    material = "metal" if radius < CORE_RADIUS_METERS else "silicate"
    assert profile["state"] == center["state"] == "single"
    portion, = profile["portions"]
    point, = center["owners"]
    assert portion["material"] == point["name"] == material and portion["version"] == point["version"] == 1
    assert portion["originAddress"] == point["volume"] == owner
    assert portion["identifier"] == point["identifier"] and point["ordinal"] == 0
    energy = verify_stock(portion, initial=initial)
    if material == "silicate":
        verify_silicate(profile["silicate"], energy, volume["depthMeters"])
    else:
        assert "silicate" not in profile, (volume["depthMeters"], material, profile)
    mass = portion["massKilograms"]
    assert mass > 0 and profile["densityKilogramsPerCubicMeter"] == mass / profile["ownerVolumeCubicMeters"]
    require_match("density (kg/m³)", profile["densityKilogramsPerCubicMeter"], DENSITY[material])
    expected = energy - REFERENCE_ENERGY[material]
    assert profile[DEVIATION_FIELD] == expected, (address, profile[DEVIATION_FIELD], expected, "J/kg")
    assert profile["ownerSpecificInternalEnergyJoulesPerKilogram"] == profile["specificInternalEnergyJoulesPerKilogram"]
    assert voxel["centerSpecificInternalEnergyJoulesPerKilogram"] == energy
    assert point["specificInternalEnergyJoulesPerKilogram"] == energy
    assert profile["specificInternalEnergyJoulesPerKilogram"] == energy


def verify_volume_profiles(volume, depth, probe=None, *, initial=False):
    assert volume["depthMeters"] == depth, (volume["depthMeters"], depth)
    verify_material_profile(volume, initial=initial)
    verify_hydrostatics(volume["hydrostatics"], depth)
    if probe is not None:
        assert probe["volumeDepthMeters"] == depth
        assert probe["materialProfile"] == volume["materialProfile"]
        assert probe["hydrostatics"] == volume["hydrostatics"]


def verify_voxel_material(voxel):
    stocks = {stock["identifier"]: stock for stock in voxel["ownerStocks"]}
    assert len(stocks) == len(voxel["ownerStocks"])
    energies = []
    observed = set()
    for share in voxel["shares"]:
        if share["state"] == "empty":
            assert not share["owners"]
            assert share["projectedMassKilograms"] == share["projectedInternalEnergyJoules"] == 0
            continue
        assert share["state"] == "single" and share["frame"]["kind"] == "root"
        point, = share["owners"]
        identifier = point["identifier"]
        observed.add(identifier)
        stock = stocks[identifier]
        material = point["name"]
        assert stock["material"] == material and stock["version"] == point["version"] == 1
        assert stock["owner"] == {"volume": point["volume"], "ordinal": 0}
        mass = share["volumeCubicMeters"] * DENSITY[material]
        require_match("projected voxel mass (kg)", share["projectedMassKilograms"], mass)
        energy = verify_stock(stock)
        require_match("projected voxel energy (J)", share["projectedInternalEnergyJoules"], mass * energy)
        assert energy == point["specificInternalEnergyJoulesPerKilogram"]
        energies.append(energy)
    assert observed == stocks.keys()
    assert voxel["minimumSpecificInternalEnergyJoulesPerKilogram"] == min(energies, default=None)
    assert voxel["maximumSpecificInternalEnergyJoulesPerKilogram"] == max(energies, default=None)
