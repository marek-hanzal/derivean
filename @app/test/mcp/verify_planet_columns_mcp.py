"""Independent closure checks on the depth samples of one committed column."""

import math

CONVECTION_FIELD = "peakConvectiveFluxWattsPerSquareMeter"
BUOYANCY_FIELD = "upperLayerBuoyancyMetersPerSecondSquared"
SPEED_FIELD = "peakSpeedMetersPerSecond"
LATERAL_FLOW = "lateralToNeighborKilogramsPerSecond"
RADIAL_FLOW = "innerFaceOutwardKilogramsPerSecond"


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


def verify_flow(cell, at_origin):
    layers = cell["interiorLayers"]
    peak_flow = max(abs(value) for layer in layers for value in (*layer[LATERAL_FLOW], layer[RADIAL_FLOW]))
    outer_flow = 0  # Sealed surface. Each deeper layer shares the face above it.
    peak_speed = 0
    for depth, layer in enumerate(layers):
        pressure = layer["dynamicPressurePascals"]
        velocity = layer["velocityMetersPerSecond"]
        assert math.isfinite(pressure) and len(velocity) == 3 and all(map(math.isfinite, velocity))
        mass = math.fsum(part["massKilograms"] for part in layer["portions"])
        for axis, component in enumerate(velocity):
            momentum = math.fsum(part["momentumKilogramMetersPerSecond"][axis] for part in layer["portions"])
            require_match("velocity (m/s)", component, momentum / mass)
        speed = math.hypot(*velocity)
        peak_speed = max(peak_speed, speed)
        radial = math.fsum(component * direction for component, direction in zip(velocity, cell["unitDirection"]))
        # Near a tangent, the three signed terms can cancel down to roundoff.
        assert abs(layer["radialVelocityMetersPerSecond"] - radial) <= 4 * math.ulp(speed), (depth, radial, velocity)
        assert len(layer[LATERAL_FLOW]) == len(cell["neighbors"])
        outgoing = [outer_flow, -layer[RADIAL_FLOW], *layer[LATERAL_FLOW]]
        assert all(map(math.isfinite, outgoing))
        # Allow solver residual relative to throughput, plus a column-scale floor at quiet faces.
        tolerance = 1e-7 * math.fsum(map(abs, outgoing)) + 1e-12 * peak_flow
        assert abs(math.fsum(outgoing)) <= tolerance, (depth, outgoing, "kg/s", tolerance)
        outer_flow = layer[RADIAL_FLOW]
        if at_origin:
            assert pressure == speed == peak_flow == 0
    assert outer_flow == 0  # Sealed core.
    require_match("peak 3D speed (m/s)", cell[SPEED_FIELD], peak_speed)


def verify_moving_column(client, state):
    ranked = client.call("game_query_planet_cells", {"field": SPEED_FIELD, "limit": 1})
    fastest = ranked["cells"][0]
    cell = client.call("game_get_planet_cell", {"cellIndex": fastest["cellIndex"]})
    assert 0 < cell[SPEED_FIELD] == fastest["value"] == fastest[SPEED_FIELD] == ranked["statistics"]["maximum"]
    verify_column(state, cell)
    layers = cell["interiorLayers"]
    assert any(layer["dynamicPressurePascals"] != 0 for layer in layers)
    assert any(layer[RADIAL_FLOW] != 0 for layer in layers)
    side = max(range(len(cell["neighbors"])), key=lambda index: max(abs(layer[LATERAL_FLOW][index]) for layer in layers))
    assert any(layer[LATERAL_FLOW][side] != 0 for layer in layers)
    shared = cell["neighbors"][side]
    adjacent = client.call("game_get_planet_cell", {"cellIndex": shared["cellIndex"]})
    for result in (ranked, cell, adjacent):
        assert result["worldRunIdentifier"] == state["worldRunIdentifier"]
        assert result["snapshotRevision"] == state["snapshotRevision"]
        assert result["observedClock"] == state["elapsedClock"]
    assert adjacent[SPEED_FIELD] == shared[SPEED_FIELD]
    reverse = next(index for index, edge in enumerate(adjacent["neighbors"]) if edge["edgeIndex"] == shared["edgeIndex"])
    assert adjacent["neighbors"][reverse]["cellIndex"] == cell["cellIndex"]
    assert len(layers) == len(adjacent["interiorLayers"])
    for local, neighbor in zip(layers, adjacent["interiorLayers"]):
        assert local[LATERAL_FLOW][side] == -neighbor[LATERAL_FLOW][reverse]


def verify_column(state, cell):
    ocean, core, atmosphere = state["magmaOcean"], state["liquidCore"], state["atmosphere"]
    layers = cell["interiorLayers"]
    assert len(layers) == ocean["layerCount"] > 1
    at_origin = state["elapsedClock"] == {"epochSeconds": 0, "localSeconds": 0}
    verify_flow(cell, at_origin)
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
        if at_origin:
            assert portion["momentumKilogramMetersPerSecond"] == [0, 0, 0]
        assert portion["potentialTemperatureKelvin"] > 0 and 0 <= portion["meltFraction"] <= 1
        assert portion["impactHeatingJoules"] > 0
    for field in ("meltFraction", "potentialTemperatureKelvin"):
        weighted = math.fsum(part[field] * part["massKilograms"] for part in portions)
        require_match(field, weighted / cell["silicateMassKilograms"], cell[field])
    if at_origin:
        # The impact deposit remains attached to its original volume as enthalpy moves between columns.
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
