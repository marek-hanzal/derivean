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
        initial_isostasy = initial_state["secularThermal"]["isostasy"]
        assert initial_crust["continentalAreaFraction"] == 0.0, initial_crust
        assert initial_crust["maximumCrustThicknessMeters"] == 0.0, initial_crust
        assert initial_crust["continentalCrustOnsetAgeYears"] is None, initial_crust
        assert initial_crust["massBalanceWithinTolerance"] is True, initial_crust
        assert abs(initial_crust["relativeMassBalanceResidual"]) <= 1.0e-12, initial_crust
        assert initial_isostasy["minimumElevationMeters"] == 0.0 and initial_isostasy["maximumElevationMeters"] == 0.0
        assert initial_isostasy["maximumIsostaticDisequilibriumMeters"] == 0.0
        assert len(initial_isostasy["hypsometricAreaFractions"]) == 16
        assert math.isclose(math.fsum(initial_isostasy["hypsometricAreaFractions"]), 1.0, rel_tol=1e-12)
        initial_crust_temperature_query = client.call("game_query_planet_cells", {
            "field": "crustMeanTemperatureKelvin",
            "limit": 4,
        })
        assert (
            initial_crust_temperature_query["matchingCellCount"] == 0
            and initial_crust_temperature_query["statistics"] is None
        )

        # 2. Advance 3.0 Gyr into mature Proterozoic tectonics so ridges, oceanic subduction, slab pull, and continents emerge.
        client.call("game_step", {"seconds": 3_000_000_000.0 * year_seconds})
        state = client.await_step()
        assert state["status"] == "ready"
        secular = state["secularThermal"]
        crust = secular["crust"]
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
        assert secular["meanCrustTemperatureKelvin"] > 250.0, secular
        assert secular["meanMantleToCrustHeatFluxWattsPerSquareMeter"] > 0.0, secular
        assert secular["crustRadiogenicPowerWatts"] > 0.0 and secular["mantleRadiogenicPowerWatts"] > 0.0, secular
        assert math.isclose(
            secular["mantleRadiogenicPowerWatts"] + secular["crustRadiogenicPowerWatts"],
            secular["radiogenicPowerWatts"],
            rel_tol=1e-12,
        )
        assert abs(secular["radiogenicBalanceRelativeResidual"]) <= 1.0e-12, secular
        assert crust["totalCrustRadiogenicMassKilograms"] > 0.0, crust
        assert abs(crust["relativeRadiogenicBalanceResidual"]) <= 1.0e-12, crust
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

        crust_temperature_query = client.call("game_query_planet_cells", {
            "field": "crustMeanTemperatureKelvin",
            "order": "descending",
            "limit": 4,
        })
        assert crust_temperature_query["unit"] == "K" and crust_temperature_query["statistics"]["maximum"] > 250.0
        assert math.isclose(
            crust_temperature_query["statistics"]["areaWeightedMean"],
            secular["meanCrustTemperatureKelvin"],
            rel_tol=1e-12,
        )
        crust_radiogenic_query = client.call("game_query_planet_cells", {
            "field": "crustRadiogenicHeatFluxWattsPerSquareMeter",
            "order": "descending",
            "limit": 4,
        })
        assert crust_radiogenic_query["unit"] == "W/m^2" and crust_radiogenic_query["statistics"]["maximum"] > 0.0
        basal_flux_query = client.call("game_query_planet_cells", {
            "field": "mantleToCrustHeatFluxWattsPerSquareMeter",
            "order": "descending",
            "limit": 4,
        })
        assert basal_flux_query["unit"] == "W/m^2" and math.isclose(
            basal_flux_query["statistics"]["areaWeightedMean"],
            secular["meanMantleToCrustHeatFluxWattsPerSquareMeter"],
            rel_tol=1e-12,
        )
        slab_cooling_query = client.call("game_query_planet_cells", {
            "field": "slabCoolingHeatFluxWattsPerSquareMeter",
            "order": "ascending",
            "limit": 4,
        })
        assert slab_cooling_query["unit"] == "W/m^2" and slab_cooling_query["statistics"]["minimum"] < -1.0e-4

        isostasy = secular["isostasy"]
        assert isostasy["maximumElevationMeters"] > 500.0 and isostasy["minimumElevationMeters"] < -500.0, isostasy
        assert abs(isostasy["meanElevationMeters"]) < 1.0e-6, isostasy
        assert isostasy["meanContinentalElevationMeters"] > isostasy["meanOceanicElevationMeters"], isostasy
        assert len(isostasy["hypsometricAreaFractions"]) == 16
        assert math.isclose(math.fsum(isostasy["hypsometricAreaFractions"]), 1.0, rel_tol=1e-12), isostasy
        elevation_query = client.call("game_query_planet_cells", {
            "field": "surfaceElevationMeters",
            "order": "descending",
            "limit": 4,
        })
        assert elevation_query["unit"] == "m" and elevation_query["matchingCellCount"] == 2562
        assert math.isclose(elevation_query["statistics"]["maximum"], isostasy["maximumElevationMeters"], rel_tol=1e-12)
        assert math.isclose(elevation_query["statistics"]["minimum"], isostasy["minimumElevationMeters"], rel_tol=1e-12)
        assert math.isclose(elevation_query["statistics"]["areaWeightedMean"], isostasy["meanElevationMeters"], abs_tol=1e-6)
        moho_query = client.call("game_query_planet_cells", {
            "field": "mohoDepthMeters",
            "order": "descending",
            "limit": 4,
        })
        assert moho_query["unit"] == "m" and math.isclose(
            moho_query["statistics"]["areaWeightedMean"], isostasy["meanMohoDepthMeters"], rel_tol=1e-12
        )
        assert math.isclose(moho_query["statistics"]["maximum"], isostasy["maximumMohoDepthMeters"], rel_tol=1e-12)

        # 4. Inspect individual cells and verify two-sided neighbor crust boundary role & subduction symmetry.
        thick_cell = client.call("game_get_planet_cell", {"cellIndex": thickness_query["cells"][0]["cellIndex"]})
        thick_state = thick_cell["state"]
        assert thick_state["crustThicknessMeters"] > 0.0
        assert 2_400.0 <= thick_state["meanCrustDensityKilogramsPerCubicMeter"] <= 3_000.0
        assert thick_state["lithosphereAgeSeconds"] >= 0.0
        assert thick_state["plateThermalAgeSeconds"] >= 0.0
        assert thick_state["crustMeanTemperatureKelvin"] > 250.0
        assert thick_state["crustColumnEnthalpyJoulesPerSquareMeter"] > 0.0
        assert thick_state["crustRadiogenicMassPerSquareMeter"] > 0.0
        assert thick_state["crustRadiogenicHeatFluxWattsPerSquareMeter"] > 0.0
        assert thick_state["upperMantleColumnMassKilogramsPerSquareMeter"] > 0.0
        assert thick_state["upperMantleRadiogenicMassPerSquareMeter"] > 0.0
        assert thick_state["lowerMantleRadiogenicMassPerSquareMeter"] > 0.0
        assert thick_state["mantleToCrustHeatFluxWattsPerSquareMeter"] > 0.0
        assert math.isfinite(thick_state["slabCoolingHeatFluxWattsPerSquareMeter"])
        assert math.isfinite(thick_state["surfaceElevationMeters"])
        assert math.isfinite(thick_state["equilibriumElevationMeters"])
        assert math.isfinite(thick_state["airyCrustalBuoyancyMeters"])
        assert math.isfinite(thick_state["thermalPrattSubsidenceMeters"])
        assert math.isfinite(thick_state["dynamicTopographyMeters"])
        assert math.isfinite(thick_state["trenchFlexureMeters"])
        assert thick_state["mohoDepthMeters"] > 0.0
        assert math.isfinite(thick_state["isostaticAdjustmentRateMetersPerSecond"])
        # Post-subduction cell must preserve exact mass-weighted divergence with its final post-crust viscosity & mass.
        post_crust_flux_sum = math.fsum(
            neighbor["edgeLengthMeters"] * neighbor["outwardNormalMassWeightedVelocityMetersPerSecond"]
            for neighbor in thick_cell["neighbors"]
        )
        assert math.isclose(
            post_crust_flux_sum * 670_000.0 / thick_cell["areaSquareMeters"],
            thick_state["mantleUpwellingVelocityMetersPerSecond"],
            rel_tol=1e-12,
            abs_tol=1e-18,
        )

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
                assert math.isclose(
                    reverse_edge["surfaceElevationDifferenceMeters"],
                    -neighbor["surfaceElevationDifferenceMeters"],
                    abs_tol=1e-12,
                )
                crust_boundary_verified = True
                break
            if crust_boundary_verified:
                break
        assert crust_boundary_verified, "Expected at least one classified crustal boundary edge"

        # 5. Reset clears crust and isostatic elevation back to zero-thickness flat magma ocean.
        after_reset = client.call("game_reset")
        reset_crust = after_reset["secularThermal"]["crust"]
        reset_isostasy = after_reset["secularThermal"]["isostasy"]
        assert reset_crust["maximumCrustThicknessMeters"] == 0.0 and reset_crust["continentalCrustOnsetAgeYears"] is None
        assert reset_isostasy["minimumElevationMeters"] == 0.0 and reset_isostasy["maximumElevationMeters"] == 0.0

        print("Crust evolution and isostasy MCP state, mass ledger, queries, and boundary symmetry passed")
