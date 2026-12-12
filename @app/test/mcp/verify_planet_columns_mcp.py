"""Independent closure checks on the depth samples of one committed column."""

import math

CONVECTION_FIELD = "peakConvectiveFluxWattsPerSquareMeter"
BUOYANCY_FIELD = "upperLayerBuoyancyMetersPerSecondSquared"


def require_match(quantity, actual, expected):
    # Covers summation over up to 10,242 polygons and roundoff in spherical volumes.
    assert math.isclose(actual, expected, rel_tol=1e-11), (quantity, actual, expected)


def verify_grid_geometry(state):
    radius = state["planetRadiusMeters"]
    assert math.isfinite(radius) and 0 < state["liquidCore"]["radiusMeters"] < radius
    area = 4 * math.pi * radius**2
    require_match("sphere area", state["totalSurfaceAreaSquareMeters"], area)
    require_match("mean spacing in meters", 1000 * state["meanCellSpacingKilometers"],
                  math.sqrt(area / state["cellCount"]))


def verify_column(state, cell):
    ocean, core, atmosphere = state["magmaOcean"], state["liquidCore"], state["atmosphere"]
    layers = cell["interiorLayers"]
    assert len(layers) == ocean["layerCount"] > 1
    surface_radius = state["planetRadiusMeters"]
    assert math.isfinite(core["boundaryTemperatureKelvin"]) and core["boundaryTemperatureKelvin"] > 0
    require_match("top depth", ocean["upperLayerDepthMeters"], surface_radius - layers[0]["sampleRadiusMeters"])
    assert cell[BUOYANCY_FIELD] == layers[0]["buoyancyMetersPerSecondSquared"]
    angle = cell["areaSquareMeters"] / surface_radius**2
    previous_radius = surface_radius
    previous_pressure = atmosphere["surfacePressurePascals"]
    portions = []
    for layer in layers:
        outer, inner = layer["outerRadiusMeters"], layer["innerRadiusMeters"]
        require_match("shared face", outer, previous_radius)
        assert outer > layer["sampleRadiusMeters"] > inner > 0
        require_match("shared pressure", layer["outerPressurePascals"], previous_pressure)
        assert previous_pressure < layer["samplePressurePascals"] < layer["innerPressurePascals"]
        previous_radius, previous_pressure = inner, layer["innerPressurePascals"]
        volume = angle * (outer**3 - inner**3) / 3
        require_match("sector volume", layer["volumeCubicMeters"], volume)
        mass = math.fsum(portion["massKilograms"] for portion in layer["portions"])
        density = layer["referenceDensityKilogramsPerCubicMeter"]
        require_match("reference density", density, mass / volume)
        gravity = layer["gravityMetersPerSecondSquared"]
        assert gravity > 0 and density > 0 and layer["temperatureKelvin"] > 0
        require_match("radial buoyancy", layer["buoyancyMetersPerSecondSquared"],
                      -gravity * layer["densityAnomalyKilogramsPerCubicMeter"] / density)
        portions.extend(layer["portions"])
    require_match("core radius", core["radiusMeters"], previous_radius)
    require_match("core pressure", core["boundaryPressurePascals"], previous_pressure)
    mantle_volume = math.fsum(layer["volumeCubicMeters"] for layer in layers) * (4 * math.pi / angle)
    require_match("mantle volume", mantle_volume, 4 * math.pi * (surface_radius**3 - core["radiusMeters"]**3) / 3)
    assert cell[CONVECTION_FIELD] == max(layer["innerFaceConvectiveFluxWattsPerSquareMeter"] for layer in layers)
    assert layers[-1]["innerFaceExchangeKilogramsPerSecond"] == layers[-1]["innerFaceConvectiveFluxWattsPerSquareMeter"] == 0
    for upper, lower in zip(layers, layers[1:]):
        rate = upper["innerFaceExchangeKilogramsPerSecond"]
        flux = upper["innerFaceConvectiveFluxWattsPerSquareMeter"]
        assert rate >= 0 and flux >= 0
        if flux > 1:
            outer, inner = upper["portions"][0], lower["portions"][0]
            difference = inner["enthalpyJoules"] / inner["massKilograms"] - outer["enthalpyJoules"] / outer["massKilograms"]
            # Subtracting nearly equal specific enthalpies loses precision near equilibrium.
            assert math.isclose(flux, rate * difference / (angle * upper["innerRadiusMeters"]**2),
                                rel_tol=1e-6, abs_tol=0.01), (flux, rate, difference)
    for portion in portions:
        elements = portion["elementMassesKilograms"]
        assert elements.keys() == cell["elementMassesKilograms"].keys()
        assert all(math.isfinite(value) and value >= 0 for value in elements.values())
        require_match("portion mass", portion["massKilograms"], math.fsum(elements.values()))
        assert portion["momentumKilogramMetersPerSecond"] == [0, 0, 0]
        assert portion["potentialTemperatureKelvin"] > 0 and 0 <= portion["meltFraction"] <= 1
        assert portion["impactHeatingJoules"] > 0
    for field in ("meltFraction", "potentialTemperatureKelvin"):
        weighted = math.fsum(part[field] * part["massKilograms"] for part in portions)
        require_match(field, weighted / cell["silicateMassKilograms"], cell[field])
    inherited = state["impact"]["inheritedEnthalpyJoulesPerKilogram"] * cell["silicateMassKilograms"]
    require_match("column heating", math.fsum(part["impactHeatingJoules"] for part in portions),
                  cell["enthalpyJoules"] - inherited)
    for element, mass in cell["elementMassesKilograms"].items():
        require_match(element, math.fsum(part["elementMassesKilograms"][element] for part in portions), mass)
    require_match("enthalpy", math.fsum(part["enthalpyJoules"] for part in portions), cell["enthalpyJoules"])
    column = cell["atmosphereColumn"]
    assert column["momentumKilogramMetersPerSecond"] == [0, 0, 0]
    assert column["gasMoles"].keys() == atmosphere["partialPressuresPascals"].keys()
    planet_moles = atmosphere["massKilograms"] / atmosphere["meanMolarMassKilogramsPerMole"]
    column_moles = planet_moles * cell["areaSquareMeters"] / state["totalSurfaceAreaSquareMeters"]
    for gas, pressure in atmosphere["partialPressuresPascals"].items():
        require_match(gas, column["gasMoles"][gas], column_moles * pressure / atmosphere["surfacePressurePascals"])
