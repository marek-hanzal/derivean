"""Check the initial metal and silicate stocks, point probes and metric voxel projections."""

import math

RADIUS_METERS = 6_371_000
CORE_RADIUS_METERS = 3_480_000
CORE_DEPTH_METERS = RADIUS_METERS - CORE_RADIUS_METERS
PLANET_MASS_KILOGRAMS = 5.9722e24
# Independent analytic shell volumes, including the Cartesian center in the inner sphere.
DENSITY = {
    "metal": 0.325 * PLANET_MASS_KILOGRAMS / (4 * math.pi * CORE_RADIUS_METERS**3 / 3),
    "silicate": 0.675 * PLANET_MASS_KILOGRAMS / (4 * math.pi * (RADIUS_METERS**3 - CORE_RADIUS_METERS**3) / 3),
}
SPECIFIC_ENERGY = {"metal": 4.5e6, "silicate": 4e6}
MATERIAL_LAYERS = ("material", "density", "specific-internal-energy")


def require_match(quantity, actual, expected):
    # Allow roundoff from integrating the grid and summing projected binary64 amounts.
    assert math.isclose(actual, expected, rel_tol=1e-11), (quantity, actual, expected)


def verify_material_profile(volume):
    depth = volume["depthMeters"]
    assert volume["planetRadiusMeters"] == RADIUS_METERS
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
    if depth <= 0:
        assert profile["state"] == "empty" and profile["portions"] == []
        assert profile["densityKilogramsPerCubicMeter"] == 0
        assert "specificInternalEnergyJoulesPerKilogram" not in profile
        assert "ownerSpecificInternalEnergyJoulesPerKilogram" not in profile
        assert not center["owners"] and voxel["centerSpecificInternalEnergyJoulesPerKilogram"] is None
        assert center["state"] == "empty"
        return

    # At a cut the outward interval owns the exact point.
    material = "metal" if depth > CORE_DEPTH_METERS else "silicate"
    assert profile["state"] == center["state"] == "single"
    portion, = profile["portions"]
    point, = center["owners"]
    assert portion["material"] == point["name"] == material and portion["version"] == point["version"] == 1
    assert portion["originAddress"] == point["volume"] == owner
    assert portion["identifier"] == point["identifier"] and point["ordinal"] == 0
    assert portion["momentumKilogramMetersPerSecond"] == [0, 0, 0]
    mass = portion["massKilograms"]
    assert mass > 0 and profile["densityKilogramsPerCubicMeter"] == mass / profile["ownerVolumeCubicMeters"]
    require_match("density (kg/m³)", profile["densityKilogramsPerCubicMeter"], DENSITY[material])
    require_match("sum of component masses (kg)", math.fsum(portion["componentMassesKilograms"].values()), mass)
    energy = portion["internalEnergyJoules"] / mass
    require_match("specific internal energy (J/kg)", energy, SPECIFIC_ENERGY[material])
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
        require_match("projected voxel energy (J)", share["projectedInternalEnergyJoules"],
                      mass * SPECIFIC_ENERGY[material])
        energy = stock["internalEnergyJoules"] / stock["massKilograms"]
        assert energy == point["specificInternalEnergyJoulesPerKilogram"]
        energies.append(energy)
    assert observed == stocks.keys()
    assert voxel["minimumSpecificInternalEnergyJoulesPerKilogram"] == min(energies, default=None)
    assert voxel["maximumSpecificInternalEnergyJoulesPerKilogram"] == max(energies, default=None)
