#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/continent-cycle/ContinentCycleFixture.hpp"

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::simulation::test::continentCycle {

// Experiment 5 (Astra Chapter 9): Oceanic Drift & Ocean Closure.
// Two tagged continental cohorts (Alpha, Beta) separated by a cold dense oceanic belt (H_th = 80 km) vs a warm young
// oceanic belt control (H_th = 12 km), driven purely by self-consistent thermal potential, negative buoyancy,
// subduction, and one-sided trench slab pull (zero prescribed basal velocity).
inline void runExperimentFiveOceanicDriftAndClosure(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        requireSimulationCondition(failures, false, "Experiment 5 acquires L=2 -> L=4 hierarchy");
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const crustalSurface::CrustalSurfaceConfiguration configuration{};

    const double thirtyTwoDegreesRadians = 32.0 * (std::numbers::pi / 180.0);
    const core::Vector3Double cohortAlphaCenter{std::cos(thirtyTwoDegreesRadians), -std::sin(thirtyTwoDegreesRadians),
                                                0.0};
    const core::Vector3Double cohortBetaCenter{std::cos(thirtyTwoDegreesRadians), std::sin(thirtyTwoDegreesRadians),
                                               0.0};
    constexpr double continentRadiusMeters = 900'000.0;

    struct OceanClosureOutcome {
        double initialSeparationKilometers = 0.0;
        double finalSeparationKilometers = 0.0;
        double closureKilometers = 0.0;
        double totalSubductedMassKilograms = 0.0;
        double maximumCohortConservationError = 0.0;
    };

    const auto runOceanCase = [&](double oceanThermalThicknessMeters) {
        auto state = makeControlledSurfaceState(surfaceGrid, 2U, defaultPlanetRadiusMeters);
        state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 8500.0F);
        state.thermalLithosphereThicknessMeters.assign(cellCount, 12000.0F);

        std::vector<double> cohortAlphaMask(cellCount, 0.0);
        std::vector<double> cohortBetaMask(cellCount, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            const double distanceAlpha =
                computeGreatCircleDistanceMeters(direction, cohortAlphaCenter, defaultPlanetRadiusMeters);
            const double distanceBeta =
                computeGreatCircleDistanceMeters(direction, cohortBetaCenter, defaultPlanetRadiusMeters);
            if (distanceAlpha <= continentRadiusMeters) {
                state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] = 30000.0F;
                state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cellIndex] = 6000.0F;
                state.depletedMantleKeelThicknessMeters[cellIndex] = 60000.0F;
                state.thermalLithosphereThicknessMeters[cellIndex] = 40000.0F;
                cohortAlphaMask[cellIndex] = 1.0;
            } else if (distanceBeta <= continentRadiusMeters) {
                state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] = 30000.0F;
                state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cellIndex] = 6000.0F;
                state.depletedMantleKeelThicknessMeters[cellIndex] = 60000.0F;
                state.thermalLithosphereThicknessMeters[cellIndex] = 40000.0F;
                cohortBetaMask[cellIndex] = 1.0;
            } else if (direction.coordinateX > 0.0 && std::abs(direction.coordinateY) < 0.45 &&
                       std::abs(direction.coordinateZ) < 0.45) {
                state.thermalLithosphereThicknessMeters[cellIndex] = static_cast<float>(oceanThermalThicknessMeters);
                if (distanceAlpha <= continentRadiusMeters + 550'000.0 ||
                    distanceBeta <= continentRadiusMeters + 550'000.0) {
                    state.plasticDamage[cellIndex] = 0.85F;
                }
            }
        }

        state.provenanceState = crustalSurface::initializeCrustalProvenanceState(surfaceGrid, lookup, state, 0.0);
        std::vector<double> cohortAlphaMasses(cellCount, 0.0);
        std::vector<double> cohortBetaMasses(cellCount, 0.0);
        world::CompensatedSum expectedAlphaSum{};
        world::CompensatedSum expectedBetaSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double cellMass = state.provenanceState.extractionMassKilograms[cellIndex];
            if (cohortAlphaMask[cellIndex] > 0.0) {
                cohortAlphaMasses[cellIndex] = cellMass;
                world::accumulate(expectedAlphaSum, cellMass);
            }
            if (cohortBetaMask[cellIndex] > 0.0) {
                cohortBetaMasses[cellIndex] = cellMass;
                world::accumulate(expectedBetaSum, cellMass);
            }
        }
        const std::uint32_t cohortAlpha =
            crustalSurface::registerProvenanceCohort(state.provenanceState, cohortAlphaMasses);
        const std::uint32_t cohortBeta =
            crustalSurface::registerProvenanceCohort(state.provenanceState, cohortBetaMasses);
        const double expectedMassAlpha = world::combined(expectedAlphaSum);
        const double expectedMassBeta = world::combined(expectedBetaSum);

        OceanClosureOutcome outcome{};
        outcome.initialSeparationKilometers =
            computeGreatCircleDistanceMeters(
                computeCohortCentroidDirection(surfaceGrid, state.provenanceState, cohortAlpha),
                computeCohortCentroidDirection(surfaceGrid, state.provenanceState, cohortBeta),
                defaultPlanetRadiusMeters) *
            1.0e-3;

        const double stepDurationSeconds = 2.0 * oneMillionYearsSeconds;
        const std::vector<core::Vector3Double> zeroBasalVelocities(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
        const std::vector<double> gravity(cellCount, 9.81);
        const std::vector<double> asthenosphere(cellCount, 1.0e19);
        const std::vector<double> mantleTemperature(cellCount, 1600.0);
        const std::vector<double> mantleDensity(cellCount, 3300.0);
        const std::vector<double> zeroDynamic(cellCount, 0.0);
        const std::vector<double> unitKeelSurvival(cellCount, 1.0);

        for (std::uint32_t step = 0U; step < 8U; ++step) {
            std::vector<double> thermalNegativeBuoyancy;
            const auto thinInputs =
                buildControlledThinShellInputs(surfaceGrid, lookup, state, stepDurationSeconds, zeroBasalVelocities,
                                               1.0e8, 2.0e22, 1.0e19, &thermalNegativeBuoyancy);
            const auto solved = crustalSurface::solveViscoPlasticPlateMotion(surfaceGrid, thinInputs,
                                                                             stepDurationSeconds, configuration, state);
            requireSimulationCondition(failures, solved.has_value(), "Experiment 5 plate solve succeeds");
            state.provenanceState.currentElapsedSeconds += stepDurationSeconds;
            const crustalSurface::StratigraphyEvolutionInputs stratigraphyInputs{
                .surfaceGravityMetersPerSecondSquared = gravity,
                .lithosphereThicknessMeters = thinInputs.lithosphereThicknessMeters,
                .asthenosphereViscosityPascalSeconds = asthenosphere,
                .upperMantleTemperatureKelvin = mantleTemperature,
                .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
                .dynamicTopographyMeters = zeroDynamic,
                .thermalNegativeBuoyancyMassPerSquareMeter = thermalNegativeBuoyancy,
                .localThermalKeelSurvivalFactors = unitKeelSurvival,
            };
            const auto summary = crustalSurface::evolveCrustalStratigraphy(
                surfaceGrid, *mapping, lookup, stratigraphyInputs, stepDurationSeconds, configuration, state);
            outcome.totalSubductedMassKilograms += summary.subductedCrustMassKilograms;
        }

        outcome.finalSeparationKilometers =
            computeGreatCircleDistanceMeters(
                computeCohortCentroidDirection(surfaceGrid, state.provenanceState, cohortAlpha),
                computeCohortCentroidDirection(surfaceGrid, state.provenanceState, cohortBeta),
                defaultPlanetRadiusMeters) *
            1.0e-3;
        outcome.closureKilometers = outcome.initialSeparationKilometers - outcome.finalSeparationKilometers;
        const double accountedAlpha =
            crustalSurface::computeCohortTotalAccountedMassKilograms(state.provenanceState, cohortAlpha);
        const double accountedBeta =
            crustalSurface::computeCohortTotalAccountedMassKilograms(state.provenanceState, cohortBeta);
        outcome.maximumCohortConservationError =
            std::max(std::abs(accountedAlpha - expectedMassAlpha) / std::max(expectedMassAlpha, 1.0),
                     std::abs(accountedBeta - expectedMassBeta) / std::max(expectedMassBeta, 1.0));
        return outcome;
    };

    const auto coldOutcome = runOceanCase(80000.0);
    const auto warmOutcome = runOceanCase(12000.0);

    if (currentTest.verbose) {
        std::printf("[Exp 5 Ocean Closure] cold80km(sep=%.0f->%.0f km, closure=%+.1f km, subducted=%.3e kg, "
                    "cohortErr=%.2e) | warm12km(sep=%.0f->%.0f km, closure=%+.1f km, subducted=%.3e kg, "
                    "cohortErr=%.2e)\n",
                    coldOutcome.initialSeparationKilometers, coldOutcome.finalSeparationKilometers,
                    coldOutcome.closureKilometers, coldOutcome.totalSubductedMassKilograms,
                    coldOutcome.maximumCohortConservationError, warmOutcome.initialSeparationKilometers,
                    warmOutcome.finalSeparationKilometers, warmOutcome.closureKilometers,
                    warmOutcome.totalSubductedMassKilograms, warmOutcome.maximumCohortConservationError);
    }

    requireSimulationCondition(
        failures,
        coldOutcome.totalSubductedMassKilograms > 100.0 * std::max(warmOutcome.totalSubductedMassKilograms, 1.0) &&
            coldOutcome.closureKilometers > warmOutcome.closureKilometers + 50.0 &&
            coldOutcome.closureKilometers > 3.0 * std::max(warmOutcome.closureKilometers, 1.0) &&
            coldOutcome.maximumCohortConservationError < 1.0e-13 &&
            warmOutcome.maximumCohortConservationError < 1.0e-13,
        "Experiment 5: cold 80 km oceanic belt drives negative buoyancy, subduction, and strictly faster centroid "
        "closure between cohorts A and B than warm 12 km control with < 1e-13 provenance conservation");
}

} // namespace derivean::simulation::test::continentCycle
