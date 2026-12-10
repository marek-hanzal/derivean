"""MCP verification for crustal differentiation, subduction/orogeny roles, silicate mass conservation, and queries."""

import math

from mcp_client import discover, open_game


def verify_crust_evolution_mcp(binary):
    year_seconds = 365.25 * 86400.0

    with open_game(binary, "--generation-inspector") as client:
        discover(client)
        # 1. Year-0 magma ocean has zero solid crust, no continental onset, and exact zero mass residual.
        initial_state = client.call("game_get_state")
        initial_crust = initial_state["secularThermal"]["crust"]
        assert initial_crust["continentalAreaFraction"] == 0.0, initial_crust
        assert initial_crust["maximumCrustThicknessMeters"] == 0.0, initial_crust
        assert initial_crust["continentalCrustOnsetAgeYears"] is None, initial_crust
        assert initial_crust["massBalanceWithinTolerance"] is True, initial_crust
        assert abs(initial_crust["relativeMassBalanceResidual"]) <= 1.0e-12, initial_crust

        # 2. Advance 250 Myr so magma-ocean lockup, ridge spreading, subduction, and proto-continents all emerge.
        client.call("game_step", {"seconds": 250_000_000.0 * year_seconds})
        state = client.await_step()
        assert state["status"] == "ready"
        crust = state["secularThermal"]["crust"]
        assert crust["meanOceanicCrustThicknessMeters"] > 4_000.0, crust
        assert crust["maximumCrustThicknessMeters"] > crust["meanOceanicCrustThicknessMeters"], crust
        assert crust["continentalAreaFraction"] > 0.01, crust
        assert crust["meanContinentalCrustThicknessMeters"] > crust["meanOceanicCrustThicknessMeters"], crust
        assert crust["divergentRidgeLengthMeters"] > 0.0, crust
        assert crust["oceanicSubductionLengthMeters"] > 0.0, crust
        assert crust["meanSlabPullForcePerMeterNewtons"] > 0.0, crust
        assert crust["continentalCrustOnsetAgeYears"] is not None and crust["continentalCrustOnsetAgeYears"] > 0.0
        assert crust["massBalanceWithinTolerance"] is True, crust
        assert abs(crust["relativeMassBalanceResidual"]) <= 1.0e-12, crust
        assert crust["maximumSubstepRelativeMassResidual"] <= 1.0e-12, crust
        recomputed_total_mass = (
            crust["currentMantleMassKilograms"]
            + crust["totalOceanicBasaltMassKilograms"]
            + crust["totalContinentalFelsicMassKilograms"]
            + crust["totalSedimentMassKilograms"]
        )
        recomputed_residual = recomputed_total_mass - crust["initialTotalSilicateMassKilograms"]
        assert abs(recomputed_residual) <= 1.0e-12 * crust["initialTotalSilicateMassKilograms"], crust
        assert math.isclose(
            recomputed_residual,
            crust["massBalanceResidualKilograms"],
            rel_tol=1e-9,
            abs_tol=1.0e-12 * crust["initialTotalSilicateMassKilograms"],
        )

        # 3. Verify composable cell queries on the new crustal SI fields and exact agreement with global summary.
        thickness_query = client.call("game_query_planet_cells", {
            "field": "crustThicknessMeters",
            "order": "descending",
            "limit": 8,
        })
        assert thickness_query["unit"] == "m" and thickness_query["matchingCellCount"] == 2562
        assert math.isclose(
            thickness_query["statistics"]["maximum"],
            crust["maximumCrustThicknessMeters"],
            rel_tol=1e-12,
        )
        assert math.isclose(
            thickness_query["statistics"]["areaWeightedMean"],
            crust["meanCrustThicknessMeters"],
            rel_tol=1e-12,
        )

        continental_query = client.call("game_query_planet_cells", {
            "field": "continentalCrustFraction",
            "order": "descending",
            "limit": 8,
        })
        assert continental_query["unit"] == "1" and continental_query["statistics"]["maximum"] > 0.5

        age_query = client.call("game_query_planet_cells", {
            "field": "lithosphereAgeSeconds",
            "order": "descending",
            "limit": 4,
        })
        assert age_query["unit"] == "s" and age_query["statistics"]["maximum"] > 0.0

        # 4. Inspect individual cells and verify two-sided neighbor crust boundary role & subduction symmetry.
        thick_cell = client.call("game_get_planet_cell", {"cellIndex": thickness_query["cells"][0]["cellIndex"]})
        thick_state = thick_cell["state"]
        assert thick_state["crustThicknessMeters"] > 0.0
        assert 2_400.0 <= thick_state["meanCrustDensityKilogramsPerCubicMeter"] <= 3_000.0
        assert thick_state["lithosphereAgeSeconds"] >= 0.0
        assert thick_state["plateThermalAgeSeconds"] >= 0.0

        damage_query = client.call("game_query_planet_cells", {
            "field": "lithosphereDamage",
            "order": "descending",
            "limit": 32,
        })
        crust_boundary_verified = False
        valid_roles = {
            "divergent_ridge",
            "continental_rift",
            "oceanic_subduction",
            "continental_collision",
            "transform_fault",
            "stationary_suture",
        }
        for candidate in damage_query["cells"]:
            cell = client.call("game_get_planet_cell", {"cellIndex": candidate["cellIndex"]})
            for neighbor in cell["neighbors"]:
                if neighbor["crustBoundaryRole"] == "interior":
                    continue
                assert neighbor["crustBoundaryRole"] in valid_roles, neighbor
                neighbor_cell = client.call("game_get_planet_cell", {"cellIndex": neighbor["cellIndex"]})
                reverse_edge = next(item for item in neighbor_cell["neighbors"] if item["cellIndex"] == cell["cellIndex"])
                assert reverse_edge["crustBoundaryRole"] == neighbor["crustBoundaryRole"]
                assert reverse_edge["subductingCellIndex"] == neighbor["subductingCellIndex"]
                assert reverse_edge["fluxSubductingCellIndex"] == neighbor["fluxSubductingCellIndex"]
                assert reverse_edge["slabPullForcePerMeterNewtons"] == neighbor["slabPullForcePerMeterNewtons"]
                assert reverse_edge["ridgeCrustProductionMeters"] == neighbor["ridgeCrustProductionMeters"]
                crust_boundary_verified = True
                break
            if crust_boundary_verified:
                break
        assert crust_boundary_verified, "Expected at least one classified crustal boundary edge"

        # 5. Reset clears crust back to zero-thickness magma ocean.
        after_reset = client.call("game_reset")
        reset_crust = after_reset["secularThermal"]["crust"]
        assert reset_crust["maximumCrustThicknessMeters"] == 0.0 and reset_crust["continentalCrustOnsetAgeYears"] is None

        print("Crust evolution MCP state, mass ledger, queries, and boundary symmetry passed")
