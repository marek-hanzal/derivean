# Cohesive MCP cell-inspection verifier (274 lines): checks snapshot identity consistency, polar tangent frames,
# neighbor edge antisymmetry, statistics, and filtered queries in a single live-session integration flow.
"""MCP verification for snapshot identity consistency and composable secular planet cell queries."""

import math

from mcp_client import discover, open_game


def verify_polar_velocity_projection(cell):
    longitude_radians = math.radians(cell["longitudeDegrees"])
    velocity = cell["state"]["mantleHorizontalVelocityMetersPerSecond"]
    unit_direction = cell["unitDirection"]
    east_tangent = (-math.sin(longitude_radians), 0.0, -math.cos(longitude_radians))
    cross_x = unit_direction[1] * east_tangent[2] - unit_direction[2] * east_tangent[1]
    cross_y = unit_direction[2] * east_tangent[0] - unit_direction[0] * east_tangent[2]
    cross_z = unit_direction[0] * east_tangent[1] - unit_direction[1] * east_tangent[0]
    cross_norm = math.sqrt(cross_x * cross_x + cross_y * cross_y + cross_z * cross_z)
    north_tangent = (cross_x / cross_norm, cross_y / cross_norm, cross_z / cross_norm)
    expected_east = sum(component * basis for component, basis in zip(velocity, east_tangent))
    expected_north = sum(component * basis for component, basis in zip(velocity, north_tangent))
    assert math.isclose(cell["state"]["mantleEastVelocityMetersPerSecond"], expected_east, rel_tol=1e-12, abs_tol=1e-21)
    assert math.isclose(cell["state"]["mantleNorthVelocityMetersPerSecond"], expected_north, rel_tol=1e-12, abs_tol=1e-21)


def verify_planet_cells_and_snapshot_identity(binary):
    year_seconds = 365.25 * 86400.0
    upper_mantle_thickness_meters = 670_000.0

    with open_game(binary, "--generation-inspector") as client:
        tools = discover(client)
        assert "game_get_planet_cell" in tools and "game_query_planet_cells" in tools, tools.keys()
        assert len(tools["game_get_planet_cell"].get("oneOf", [])) == 2, tools["game_get_planet_cell"]
        query_schema = tools["game_query_planet_cells"]["properties"]
        assert len(query_schema["field"]["enum"]) == 47 and query_schema["limit"]["maximum"] == 32

        # Input validation checks for game_get_planet_cell (including fractions, booleans, overflow, mixed selectors).
        for bad_lookup in (
            {},
            {"cellIndex": 0, "latitudeDegrees": 0.0, "longitudeDegrees": 0.0},
            {"cellIndex": 0, "latitudeDegrees": 0.0},
            {"latitudeDegrees": 10.0},
            {"longitudeDegrees": 20.0},
            {"cellIndex": -1},
            {"cellIndex": -1.0},
            {"cellIndex": 1.5},
            {"cellIndex": True},
            {"cellIndex": 4_294_967_296},
            {"cellIndex": 2562},
            {"latitudeDegrees": 91.0, "longitudeDegrees": 0.0},
            {"latitudeDegrees": 0.0, "longitudeDegrees": 181.0},
            {"unsupported": 1},
        ):
            client.call("game_get_planet_cell", bad_lookup, expect_error=True)

        # JSON Schema "integer" accepts integral JSON floats (1, 1.0, 1e0).
        cell_from_integer = client.call("game_get_planet_cell", {"cellIndex": 1})
        assert client.call("game_get_planet_cell", {"cellIndex": 1.0}) == cell_from_integer
        assert client.call("game_get_planet_cell", {"cellIndex": 1e0}) == cell_from_integer
        query_limit_one = client.call("game_query_planet_cells", {"field": "surfaceTemperatureKelvin", "limit": 1})
        assert client.call("game_query_planet_cells", {"field": "surfaceTemperatureKelvin", "limit": 1.0}) == query_limit_one
        assert client.call("game_query_planet_cells", {"field": "surfaceTemperatureKelvin", "limit": 1e0}) == query_limit_one

        for bad_query in (
            {},
            {"field": "unknownField"},
            {"field": "surfaceTemperatureKelvin", "order": "random"},
            {"field": "surfaceTemperatureKelvin", "limit": -1},
            {"field": "surfaceTemperatureKelvin", "limit": -1.0},
            {"field": "surfaceTemperatureKelvin", "limit": 33},
            {"field": "surfaceTemperatureKelvin", "limit": 33.0},
            {"field": "surfaceTemperatureKelvin", "limit": 1.5},
            {"field": "surfaceTemperatureKelvin", "limit": True},
            {"field": "surfaceTemperatureKelvin", "minimumValue": 500.0, "maximumValue": 400.0},
            {"field": "surfaceTemperatureKelvin", "verticalFlow": "sideways"},
            {"field": "surfaceTemperatureKelvin", "unsupported": 1},
        ):
            client.call("game_query_planet_cells", bad_query, expect_error=True)

        # Advance 1.5 Gyr into the active late-Archean mobile-lid era so mantle plumes, upwelling, and downwelling are active.
        client.call("game_step", {"seconds": 1_500_000_000.0 * year_seconds})
        state = client.await_step()
        assert state["status"] == "ready"
        secular = state["secularThermal"]
        assert secular["activePlumeCount"] > 0 and secular["rootMeanSquareMantleSpeedMetersPerSecond"] > 0.0

        events = client.call("game_find_planet_events")
        hottest = client.call("game_query_planet_cells", {
            "field": "mantlePotentialTemperatureKelvin",
            "order": "descending",
            "limit": 5,
        })
        coldest = client.call("game_query_planet_cells", {
            "field": "mantlePotentialTemperatureKelvin",
            "order": "ascending",
            "limit": 3,
        })

        expected_identity = (state["worldRunIdentifier"], state["snapshotRevision"], state["elapsedClock"])
        for reply in (events, hottest, coldest):
            assert (reply["worldRunIdentifier"], reply["snapshotRevision"], reply["observedClock"]) == expected_identity

        # Verify area-weighted global statistics match the authoritative secular summary.
        assert hottest["totalCellCount"] == hottest["matchingCellCount"] == 2562 and hottest["unit"] == "K"
        assert math.isclose(hottest["matchingAreaFraction"], 1.0, rel_tol=1e-12)
        statistics = hottest["statistics"]
        assert math.isclose(statistics["areaWeightedMean"], secular["meanMantlePotentialTemperatureKelvin"], rel_tol=1e-12)
        assert statistics["areaWeightedStandardDeviation"] >= 0.0
        percentiles = statistics["areaWeightedPercentiles"]
        ordered_quantiles = [
            statistics["minimum"],
            percentiles["percentile05"],
            percentiles["percentile25"],
            percentiles["percentile50"],
            percentiles["percentile75"],
            percentiles["percentile95"],
            statistics["maximum"],
        ]
        assert ordered_quantiles == sorted(ordered_quantiles), ordered_quantiles
        assert len(hottest["cells"]) == 5 and len(coldest["cells"]) == 3
        assert hottest["cells"][0]["value"] == statistics["maximum"]
        assert coldest["cells"][0]["value"] == statistics["minimum"]
        assert [cell["value"] for cell in hottest["cells"]] == sorted((cell["value"] for cell in hottest["cells"]), reverse=True)
        assert [cell["value"] for cell in coldest["cells"]] == sorted(cell["value"] for cell in coldest["cells"])

        # Verify singleton high-magnitude enthalpy query preserves exact mean and zero spread.
        cell_zero = client.call("game_get_planet_cell", {"cellIndex": 0})
        cell_zero_enthalpy = cell_zero["state"]["mantleColumnEnthalpyJoulesPerSquareMeter"]
        singleton = client.call("game_query_planet_cells", {
            "field": "mantleColumnEnthalpyJoulesPerSquareMeter",
            "minimumValue": cell_zero_enthalpy,
            "maximumValue": cell_zero_enthalpy,
        })
        assert singleton["matchingCellCount"] >= 1
        singleton_statistics = singleton["statistics"]
        assert singleton_statistics["minimum"] == singleton_statistics["areaWeightedMean"] == singleton_statistics["maximum"] == cell_zero_enthalpy
        assert singleton_statistics["areaWeightedStandardDeviation"] == 0.0
        assert all(value == cell_zero_enthalpy for value in singleton_statistics["areaWeightedPercentiles"].values())

        # Verify unequal-area subset weighting against independent Python formula.
        subset_floor = hottest["cells"][4]["value"]
        subset = client.call("game_query_planet_cells", {
            "field": "mantlePotentialTemperatureKelvin",
            "minimumValue": subset_floor,
            "limit": 32,
        })
        assert 5 <= subset["matchingCellCount"] == len(subset["cells"]) <= 32
        subset_areas = [cell["areaSquareMeters"] for cell in subset["cells"]]
        assert max(subset_areas) > min(subset_areas)
        total_subset_area = math.fsum(subset_areas)
        expected_mean = math.fsum(cell["areaSquareMeters"] * cell["value"] for cell in subset["cells"]) / total_subset_area
        expected_variance = math.fsum(
            cell["areaSquareMeters"] * (cell["value"] - expected_mean) ** 2 for cell in subset["cells"]
        ) / total_subset_area
        assert math.isclose(subset["statistics"]["areaWeightedMean"], expected_mean, rel_tol=1e-13)
        assert math.isclose(subset["statistics"]["areaWeightedStandardDeviation"], math.sqrt(expected_variance), rel_tol=1e-12)

        # Independent non-singleton weighted-percentile oracle (sorted cumulative area scan).
        sorted_subset = sorted(subset["cells"], key=lambda item: (item["value"], item["cellIndex"]))
        subset_percentiles = subset["statistics"]["areaWeightedPercentiles"]
        for key, quantile in (
            ("percentile05", 0.05),
            ("percentile25", 0.25),
            ("percentile50", 0.50),
            ("percentile75", 0.75),
            ("percentile95", 0.95),
        ):
            target_area = quantile * total_subset_area
            cumulative_area = 0.0
            expected_quantile = sorted_subset[-1]["value"]
            for sample in sorted_subset:
                cumulative_area += sample["areaSquareMeters"]
                if cumulative_area >= target_area:
                    expected_quantile = sample["value"]
                    break
            assert math.isclose(subset_percentiles[key], expected_quantile, rel_tol=1e-13), (
                key, subset_percentiles[key], expected_quantile
            )

        # Verify verticalFlow filtering and limit=0 statistics-only queries against secularThermal summary.
        upwelling_statistics = client.call("game_query_planet_cells", {
            "field": "mantleUpwellingVelocityMetersPerSecond",
            "verticalFlow": "upwelling",
            "limit": 0,
        })
        assert upwelling_statistics["cells"] == [] and upwelling_statistics["matchingCellCount"] > 0
        assert math.isclose(upwelling_statistics["matchingAreaFraction"], secular["upwellingAreaFraction"], rel_tol=1e-12)
        assert math.isclose(
            upwelling_statistics["statistics"]["maximum"],
            secular["maximumMantleUpwellingVelocityMetersPerSecond"],
            rel_tol=1e-12,
        )

        downwelling = client.call("game_query_planet_cells", {
            "field": "mantleUpwellingVelocityMetersPerSecond",
            "verticalFlow": "downwelling",
            "order": "ascending",
            "limit": 4,
        })
        assert downwelling["matchingCellCount"] > 0 and all(cell["value"] < 0.0 for cell in downwelling["cells"])
        assert math.isclose(
            abs(downwelling["statistics"]["minimum"]),
            secular["maximumMantleDownwellingVelocityMetersPerSecond"],
            rel_tol=1e-12,
        )

        empty_query = client.call("game_query_planet_cells", {
            "field": "mantlePotentialTemperatureKelvin",
            "minimumValue": 1.0e12,
        })
        assert empty_query["matchingCellCount"] == 0 and empty_query["matchingAreaSquareMeters"] == 0.0
        assert empty_query["statistics"] is None and empty_query["cells"] == []

        # Verify both polar cells use the same geographic frame for coordinates and east/north velocity projections.
        verify_polar_velocity_projection(client.call("game_get_planet_cell", {"latitudeDegrees": 90.0, "longitudeDegrees": 0.0}))
        verify_polar_velocity_projection(client.call("game_get_planet_cell", {"latitudeDegrees": -90.0, "longitudeDegrees": 0.0}))

        # Inspect top plume cell by index & coordinates, verify discrete divergence and edge antisymmetry.
        plume_index = hottest["cells"][0]["cellIndex"]
        cell = client.call("game_get_planet_cell", {"cellIndex": plume_index})
        assert (cell["worldRunIdentifier"], cell["snapshotRevision"], cell["observedClock"]) == expected_identity
        assert cell["cellIndex"] == plume_index and cell["polygonSideCount"] in (5, 6)
        assert len(cell["neighbors"]) == cell["polygonSideCount"]
        assert cell["state"]["mantlePotentialTemperatureKelvin"] == hottest["cells"][0]["value"]
        assert client.call("game_get_planet_cell", {
            "latitudeDegrees": cell["latitudeDegrees"],
            "longitudeDegrees": cell["longitudeDegrees"],
        }) == cell

        edge_flux_sum = math.fsum(
            neighbor["edgeLengthMeters"] * neighbor["outwardNormalMassWeightedVelocityMetersPerSecond"]
            for neighbor in cell["neighbors"]
        )
        reconstructed_upwelling = edge_flux_sum * upper_mantle_thickness_meters / cell["areaSquareMeters"]
        assert math.isclose(
            reconstructed_upwelling,
            cell["state"]["mantleUpwellingVelocityMetersPerSecond"],
            rel_tol=1e-12,
            abs_tol=1e-18,
        )

        first_neighbor_edge = cell["neighbors"][0]
        neighbor_cell = client.call("game_get_planet_cell", {"cellIndex": first_neighbor_edge["cellIndex"]})
        reverse_edge = next(item for item in neighbor_cell["neighbors"] if item["cellIndex"] == plume_index)
        assert reverse_edge["edgeIndex"] == first_neighbor_edge["edgeIndex"]
        assert reverse_edge["edgeLengthMeters"] == first_neighbor_edge["edgeLengthMeters"]
        assert reverse_edge["centerDistanceMeters"] == first_neighbor_edge["centerDistanceMeters"]
        assert math.isclose(
            reverse_edge["mantlePotentialTemperatureDifferenceKelvin"],
            -first_neighbor_edge["mantlePotentialTemperatureDifferenceKelvin"],
            abs_tol=1e-12,
        )
        assert math.isclose(
            reverse_edge["outwardNormalVelocityMetersPerSecond"],
            -first_neighbor_edge["outwardNormalVelocityMetersPerSecond"],
            rel_tol=1e-15,
            abs_tol=1e-24,
        )

        # Reset must increment identity across every tool and keep constant year-zero melt fraction exact (std == 0).
        after_reset = client.call("game_reset")
        assert after_reset["worldRunIdentifier"] == state["worldRunIdentifier"] + 1
        assert after_reset["snapshotRevision"] > state["snapshotRevision"]
        reset_cell = client.call("game_get_planet_cell", {"cellIndex": plume_index})
        reset_constant = client.call("game_query_planet_cells", {"field": "mantleMeltFraction", "limit": 0})
        reset_events = client.call("game_find_planet_events")
        reset_identity = (after_reset["worldRunIdentifier"], after_reset["snapshotRevision"], after_reset["elapsedClock"])
        for reply in (reset_cell, reset_constant, reset_events):
            assert (reply["worldRunIdentifier"], reply["snapshotRevision"], reply["observedClock"]) == reset_identity
        constant_statistics = reset_constant["statistics"]
        assert constant_statistics["minimum"] == constant_statistics["areaWeightedMean"] == constant_statistics["maximum"] == 1.0
        assert constant_statistics["areaWeightedStandardDeviation"] == 0.0

        print("Planet cell MCP inspection, polar frame, statistics, edge antisymmetry, and snapshot identity passed")
