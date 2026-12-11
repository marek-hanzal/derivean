"""MCP verification for tectonic plates, lithosphere stress/damage, boundary symmetry, and NNR invariants."""

import math

from mcp_client import discover, open_game


def verify_tectonic_plates_mcp(binary):
    year_seconds = 365.25 * 86400.0
    planet_radius_meters = 6_371_000.0

    with open_game(binary, "--generation-inspector") as client:
        discover(client)
        # 1. Year-0 magma ocean has zero active plates, zero stress, and no tectonics onset age.
        initial_state = client.call("game_get_state")
        initial_plates = initial_state["secularThermal"]["tectonicPlates"]
        assert initial_plates["activePlateCount"] == 0, initial_plates
        assert initial_plates["meanLithosphereStressPascals"] == 0.0
        assert initial_plates["maximumLithosphereStressPascals"] == 0.0
        assert initial_plates["plateTectonicsOnsetAgeYears"] is None

        # 2. Advance 1.5 Gyr past magma-ocean lockup and early stagnant lid into sustained mobile-lid rigid plates.
        client.call("game_step", {"seconds": 1_500_000_000.0 * year_seconds})
        state = client.await_step()
        assert state["status"] == "ready"
        plates = state["secularThermal"]["tectonicPlates"]
        assert plates["activePlateCount"] >= 3, plates
        assert plates["rootMeanSquarePlateSpeedMetersPerSecond"] > 0.0, plates
        assert plates["maximumPlateSpeedMetersPerSecond"] >= plates["rootMeanSquarePlateSpeedMetersPerSecond"]
        assert plates["divergentBoundaryLengthMeters"] > 0.0, plates
        assert plates["convergentBoundaryLengthMeters"] > 0.0, plates
        assert plates["transformBoundaryLengthMeters"] > 0.0, plates
        assert plates["meanLithosphereStressPascals"] > 0.0, plates
        assert plates["rupturedEdgeFraction"] >= 0.03, plates
        assert plates["plateTectonicsOnsetAgeYears"] is not None and plates["plateTectonicsOnsetAgeYears"] > 0.0
        expected_angular_scale = plates["rootMeanSquarePlateSpeedMetersPerSecond"] / planet_radius_meters
        assert plates["netLithosphereRotationRadiansPerSecond"] <= 1.0e-12 * max(1.0e-20, expected_angular_scale)

        # 3. Verify composable cell queries on the new tectonic fields and global mean agreement.
        stress_query = client.call("game_query_planet_cells", {
            "field": "lithosphereStressPascals",
            "order": "descending",
            "limit": 5,
        })
        assert stress_query["unit"] == "Pa" and stress_query["matchingCellCount"] == 2562
        assert math.isclose(
            stress_query["statistics"]["areaWeightedMean"],
            plates["meanLithosphereStressPascals"],
            rel_tol=1e-12,
        )
        assert math.isclose(
            stress_query["statistics"]["maximum"],
            plates["maximumLithosphereStressPascals"],
            rel_tol=1e-12,
        )

        speed_query = client.call("game_query_planet_cells", {
            "field": "plateSpeedMetersPerSecond",
            "order": "descending",
            "limit": 8,
        })
        assert speed_query["unit"] == "m/s" and speed_query["matchingCellCount"] == 2562
        assert math.isclose(
            speed_query["statistics"]["maximum"],
            plates["maximumPlateSpeedMetersPerSecond"],
            rel_tol=1e-12,
        )
        assert all(entry["plateIdentifier"] > 0 for entry in speed_query["cells"])

        # 4. Find a plate boundary edge from the highest-damage cells and verify exact two-sided edge symmetry.
        damage_query = client.call("game_query_planet_cells", {
            "field": "lithosphereDamage",
            "order": "descending",
            "limit": 32,
        })
        assert damage_query["unit"] == "1" and damage_query["statistics"]["maximum"] >= 0.5
        boundary_verified = False
        for candidate in damage_query["cells"]:
            cell = client.call("game_get_planet_cell", {"cellIndex": candidate["cellIndex"]})
            cell_plate_identifier = cell["state"]["plateIdentifier"]
            assert cell_plate_identifier > 0
            velocity = cell["state"]["plateVelocityMetersPerSecond"]
            direction = cell["unitDirection"]
            radial_leak = abs(sum(component * normal for component, normal in zip(velocity, direction)))
            assert radial_leak <= 1.0e-14 * max(1.0, cell["state"]["plateSpeedMetersPerSecond"])

            for neighbor in cell["neighbors"]:
                if neighbor["boundaryKind"] == "interior":
                    assert neighbor["plateIdentifier"] == cell_plate_identifier
                    continue
                assert neighbor["plateIdentifier"] != cell_plate_identifier
                assert neighbor["boundaryKind"] in ("divergent", "convergent", "transform", "stationary")
                neighbor_cell = client.call("game_get_planet_cell", {"cellIndex": neighbor["cellIndex"]})
                reverse_edge = next(item for item in neighbor_cell["neighbors"] if item["cellIndex"] == cell["cellIndex"])
                assert reverse_edge["edgeIndex"] == neighbor["edgeIndex"]
                assert reverse_edge["boundaryKind"] == neighbor["boundaryKind"]
                assert reverse_edge["edgeDamage"] == neighbor["edgeDamage"]
                assert reverse_edge["edgeStressPascals"] == neighbor["edgeStressPascals"]
                assert reverse_edge["normalConvergenceMetersPerSecond"] == neighbor["normalConvergenceMetersPerSecond"]
                assert reverse_edge["tangentialSlipMetersPerSecond"] == neighbor["tangentialSlipMetersPerSecond"]
                boundary_verified = True
                break
            if boundary_verified:
                break
        assert boundary_verified, "Expected at least one classified plate boundary edge among top-damaged cells"

        # 5. Verify polar plate velocity projections use the canonical geographic tangent frame.
        for latitude_degrees in (90.0, -90.0):
            polar_cell = client.call("game_get_planet_cell", {"latitudeDegrees": latitude_degrees, "longitudeDegrees": 0.0})
            longitude_radians = math.radians(polar_cell["longitudeDegrees"])
            east_tangent = (-math.sin(longitude_radians), 0.0, -math.cos(longitude_radians))
            unit_direction = polar_cell["unitDirection"]
            cross = (
                unit_direction[1] * east_tangent[2] - unit_direction[2] * east_tangent[1],
                unit_direction[2] * east_tangent[0] - unit_direction[0] * east_tangent[2],
                unit_direction[0] * east_tangent[1] - unit_direction[1] * east_tangent[0],
            )
            cross_norm = math.sqrt(sum(component * component for component in cross))
            north_tangent = tuple(component / cross_norm for component in cross)
            plate_velocity = polar_cell["state"]["plateVelocityMetersPerSecond"]
            assert math.isclose(
                polar_cell["state"]["plateEastVelocityMetersPerSecond"],
                sum(component * basis for component, basis in zip(plate_velocity, east_tangent)),
                rel_tol=1e-12,
                abs_tol=1e-21,
            )
            assert math.isclose(
                polar_cell["state"]["plateNorthVelocityMetersPerSecond"],
                sum(component * basis for component, basis in zip(plate_velocity, north_tangent)),
                rel_tol=1e-12,
                abs_tol=1e-21,
            )

        # 6. Reset clears tectonic plates and onset timestamp back to Year-0 magma ocean.
        after_reset = client.call("game_reset")
        reset_plates = after_reset["secularThermal"]["tectonicPlates"]
        assert reset_plates["activePlateCount"] == 0 and reset_plates["plateTectonicsOnsetAgeYears"] is None

        print("Tectonic plates MCP state, queries, tangency, boundary symmetry, and reset passed")
