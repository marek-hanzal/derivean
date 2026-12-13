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
# Dziewonski & Anderson (1981), PREM Table I, density in g/cm³ at the two
# upper midpoints. Only the ratio survives the common dry silicate mass budget.
BASAL_RADIUS_METERS = RADIUS_METERS - SILICATE_CUTS_METERS[-1]
DENSITY_RATIO = (2.6910 + 0.6924 * 127 / 128) / (7.1089 - 3.8045 * 123 / 128)
WEIGHTED_VOLUME = 4 * math.pi / 3 * (BASAL_RADIUS_METERS**3 - CORE_RADIUS_METERS**3
                                     + DENSITY_RATIO * (RADIUS_METERS**3 - BASAL_RADIUS_METERS**3))
BASAL_DENSITY = 0.675 * PLANET_MASS_KILOGRAMS / WEIGHTED_VOLUME
# The upper silicate density also converts the common circulation mass rate.
DENSITY = {
    "metal": 0.325 * PLANET_MASS_KILOGRAMS / (4 * math.pi * CORE_RADIUS_METERS**3 / 3),
    "silicate": DENSITY_RATIO * BASAL_DENSITY,
}
REFERENCE_ENERGY = {"metal": 4_500_000, "silicate": 4_000_000}
DEVIATION_FIELD = "specificEnergyDeviationJoulesPerKilogram"
# The reference grid has 21 transition planes and four silicate intervals.
BOTTOM_SILICATE_PLANE = 21
TOP_SILICATE_PLANE = BOTTOM_SILICATE_PLANE + len(SILICATE_CUTS_METERS)
BASAL_PLANE = TOP_SILICATE_PLANE - 1
MAXIMUM_HEIGHT_METERS = SILICATE_CUTS_METERS[-1] / 2
COOLING_DEPTH_METERS = 50_000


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


def reference_hydrostatics(depth):
    # The reference pressure uses undeformed radii, even when another stock occupies the point.
    radius = reference_radius(depth)
    mass = pressure = density = enclosed = bottom = 0
    for outer, rock in ((CORE_RADIUS_METERS, DENSITY["metal"]), (BASAL_RADIUS_METERS, BASAL_DENSITY),
                        (RADIUS_METERS, DENSITY["silicate"])):
        factor = 4 * math.pi * rock / 3
        if radius >= bottom:
            mass += factor * (min(radius, outer)**3 - bottom**3)
        if bottom <= radius < outer:
            density = rock
        if radius < outer:
            # M(r) = factor*r³ + excess. Mean 1/r² on [inner, outer] is 1/(inner*outer).
            # The central sphere has no excess. Factor out even nanometre-scale overburden.
            inner = max(radius, bottom)
            excess = enclosed - factor * bottom**3
            mean = factor * (inner + outer) / 2 + (excess / (inner * outer) if bottom else 0)
            pressure += rock * GRAVITATIONAL_CONSTANT * (outer - inner) * mean
        enclosed += factor * (outer**3 - bottom**3)
        bottom = outer
    gravity = GRAVITATIONAL_CONSTANT * mass / radius**2 if radius else 0
    return {"enclosedMassKilograms": mass, "gravityMetersPerSecondSquared": gravity,
            "pressurePascals": pressure, "referenceDensityKilogramsPerCubicMeter": density}


def verify_hydrostatics(sample, depth):
    expected = reference_hydrostatics(depth)
    assert sample.keys() == expected.keys(), (depth, sample)
    for field, value in expected.items():
        require_match(f"{field} at depth {depth} m", sample[field], value)


def signed_count(encoded):
    assert len(encoded) == 32 and all(digit in "0123456789abcdef" for digit in encoded), encoded
    return int.from_bytes(bytes.fromhex(encoded), "big", signed=True)


def balance_counts(stock):
    # Balance v2 stores five signed 128-bit words.
    version, payload = stock["exactBalance"].split(":")
    assert version == "2" and len(payload) == 160
    return tuple(signed_count(payload[start:start + 32]) for start in range(0, 160, 32))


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
    assert stock["binary64MassStepKilograms"] == mass - math.nextafter(mass, 0)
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


def sector_volume(area, lower, upper, radius=RADIUS_METERS):
    # Area is measured at the reference surface even when the swept face lies deeper.
    # Factoring out the thickness also preserves sub-metre displacements.
    return area * (upper - lower) * (radius**2 + radius * (lower + upper)
                                    + (lower**2 + lower * upper + upper**2) / 3) / RADIUS_METERS**2


def owner_density(material, address):
    if material == "silicate" and address["root"][2] <= BASAL_PLANE:
        return BASAL_DENSITY
    return DENSITY[material]


def verify_material_profile(volume, area, *, initial):
    depth = volume["depthMeters"]
    height = volume["surfaceHeightMeters"]
    relief = volume["relief"]
    basal = relief["basalDisplacementMeters"]
    assert all(type(value) in (int, float) and math.isfinite(value) for value in (height, basal))
    assert relief["surfaceHeightMeters"] == height
    assert max(abs(height), abs(basal), abs(height - basal)) <= MAXIMUM_HEIGHT_METERS, (depth, height, basal)
    assert relief["thicknessMeters"] == SILICATE_CUTS_METERS[-1] + (height - basal)
    if initial:
        assert height == basal == 0 and "change" not in relief
    assert volume["planetRadiusMeters"] == RADIUS_METERS
    assert volume["outerBoundaryRadiusMeters"] == OUTER_RADIUS_METERS
    # Fixed cuts snap the requested ray to the grid. A moving interface uses the requested radius directly.
    radius = reference_radius(depth)
    empty = (RADIUS_METERS - depth if height else radius) >= RADIUS_METERS + height
    profile = volume["materialProfile"]
    address = volume["address"]
    base = dict(address, horizontalLevel=0, depthLevel=0, offset=[0, 0, 0])
    owner = profile["ownerAddress"]
    support = profile["ownerVolumeCubicMeters"]
    if radius >= RADIUS_METERS - SILICATE_CUTS_METERS[-2]:
        above_base = (RADIUS_METERS - depth if basal else radius) >= BASAL_RADIUS_METERS + basal
        plane = BASAL_PLANE + int(above_base) + int(empty)
        assert owner == dict(base, root=[*base["root"][:2], plane]), (depth, height, owner)
        limits = (-SILICATE_CUTS_METERS[-2], basal - SILICATE_CUTS_METERS[-1],
                  height, OUTER_RADIUS_METERS - RADIUS_METERS)
        lower, upper = limits[plane - BASAL_PLANE:plane - BASAL_PLANE + 2]
        require_match("displaced owner volume (m³)", support, sector_volume(area, lower, upper))
    else:
        assert owner == base, (depth, owner, base)
    if owner != base:
        surface = max(owner["root"][2], base["root"][2]) > TOP_SILICATE_PLANE
        assert profile["scope"] == ("displaced-surface" if surface else "displaced-base"), (depth, owner, base)
    elif owner == address:
        assert profile["scope"] == "volume"
        if not (height or basal) or radius < RADIUS_METERS - SILICATE_CUTS_METERS[-2]:
            assert support == volume["volumeCubicMeters"]
    else:
        assert profile["scope"] == "containing-volume" and support > volume["volumeCubicMeters"]
    voxel = volume["voxel"]
    center = voxel["centerMaterial"]
    if empty:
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
    require_match("density (kg/m³)", profile["densityKilogramsPerCubicMeter"], owner_density(material, owner))
    expected = energy - REFERENCE_ENERGY[material]
    assert profile[DEVIATION_FIELD] == expected, (address, profile[DEVIATION_FIELD], expected, "J/kg")
    assert profile["ownerSpecificInternalEnergyJoulesPerKilogram"] == profile["specificInternalEnergyJoulesPerKilogram"]
    assert voxel["centerSpecificInternalEnergyJoulesPerKilogram"] == energy
    assert point["specificInternalEnergyJoulesPerKilogram"] == energy
    assert profile["specificInternalEnergyJoulesPerKilogram"] == energy


def verify_voxel_material(voxel):
    stocks = {stock["identifier"]: stock for stock in voxel["ownerStocks"]}
    assert len(stocks) == len(voxel["ownerStocks"])
    energies = []
    observed = set()
    for share in voxel["shares"]:
        assert share["volumeCubicMeters"] > 0
        require_match("voxel share", share["volumeFraction"], share["volumeCubicMeters"] / voxel["volumeCubicMeters"])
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
        assert stock["originAddress"] == point["volume"] and point["ordinal"] == 0
        mass = share["volumeCubicMeters"] * owner_density(material, point["volume"])
        require_match("projected voxel mass (kg)", share["projectedMassKilograms"], mass)
        energy = verify_stock(stock)
        require_match("projected voxel energy (J)", share["projectedInternalEnergyJoules"], mass * energy)
        assert energy == point["specificInternalEnergyJoulesPerKilogram"]
        energies.append(energy)
    assert observed == stocks.keys()
    assert voxel["minimumSpecificInternalEnergyJoulesPerKilogram"] == min(energies, default=None)
    assert voxel["maximumSpecificInternalEnergyJoulesPerKilogram"] == max(energies, default=None)
