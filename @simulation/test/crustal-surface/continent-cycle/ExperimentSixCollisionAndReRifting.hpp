#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/continent-cycle/ContinentCycleFixture.hpp"

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::simulation::test::continentCycle {

// Experiment 6 (Astra Chapter 9): Collision, Suture Preservation & Subsequent Re-Rifting.
// Converges tagged continental cohorts Alpha and Beta into collision (shortening, thickening, suture damage,
// dual-cohort provenance survival < 1e-13), relaxes briefly, then re-rifts cleanly with 1T == 4T bitwise parity.
inline void runExperimentSixCollisionSutureAndReRifting(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        requireSimulationCondition(failures, false, "Experiment 6 acquires L=2 -> L=4 hierarchy");
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const crustalSurface::CrustalSurfaceConfiguration configuration{};

    const double twelveDegreesRadians = 12.0 * (std::numbers::pi / 180.0);
    const core::Vector3Double cohortAlphaCenter{std::cos(twelveDegreesRadians), -std::sin(twelveDegreesRadians), 0.0};
    const core::Vector3Double cohortBetaCenter{std::cos(twelveDegreesRadians), std::sin(twelveDegreesRadians), 0.0};
    constexpr double continentRadiusMeters = 950'000.0;
    constexpr double cratonCoreRadiusMeters = 700'000.0;

    auto state = makeControlledSurfaceState(surfaceGrid, 2U, defaultPlanetRadiusMeters);
    state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 7000.0F);
    state.thermalLithosphereThicknessMeters.assign(cellCount, 40000.0F);

    std::vector<double> cohortAlphaMask(cellCount, 0.0);
    std::vector<double> cohortBetaMask(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = surfaceGrid.cellDirections[cellIndex];
        const double distanceAlpha =
            computeGreatCircleDistanceMeters(direction, cohortAlphaCenter, defaultPlanetRadiusMeters);
        const double distanceBeta =
            computeGreatCircleDistanceMeters(direction, cohortBetaCenter, defaultPlanetRadiusMeters);
        if (distanceAlpha <= continentRadiusMeters) {
            state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] = 28000.0F;
            state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cellIndex] = 6000.0F;
            if (distanceAlpha <= cratonCoreRadiusMeters) {
                state.depletedMantleKeelThicknessMeters[cellIndex] = 40000.0F;
            }
            cohortAlphaMask[cellIndex] = 1.0;
        } else if (distanceBeta <= continentRadiusMeters) {
            state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] = 28000.0F;
            state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cellIndex] = 6000.0F;
            if (distanceBeta <= cratonCoreRadiusMeters) {
                state.depletedMantleKeelThicknessMeters[cellIndex] = 40000.0F;
            }
            cohortBetaMask[cellIndex] = 1.0;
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
    const std::uint32_t cohortBeta = crustalSurface::registerProvenanceCohort(state.provenanceState, cohortBetaMasses);
    const double expectedMassAlpha = world::combined(expectedAlphaSum);
    const double expectedMassBeta = world::combined(expectedBetaSum);

    const auto computeSeparationKilometers = [&](const crustalSurface::CrustalSurfaceState& currentState) noexcept {
        return computeGreatCircleDistanceMeters(
                   computeCohortCentroidDirection(surfaceGrid, currentState.provenanceState, cohortAlpha),
                   computeCohortCentroidDirection(surfaceGrid, currentState.provenanceState, cohortBeta),
                   defaultPlanetRadiusMeters) *
               1.0e-3;
    };
    const auto computeSurfaceCohortRetentionFraction = [&](const crustalSurface::CrustalSurfaceState& currentState,
                                                           std::uint32_t cohortIndex, double expectedMass) noexcept {
        world::CompensatedSum sum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            world::accumulate(sum, crustalSurface::computeCellTotalCohortMassKilograms(currentState.provenanceState,
                                                                                       cohortIndex, cellIndex));
        }
        return world::combined(sum) / std::max(expectedMass, 1.0);
    };
    const auto computeOrogenMetrics = [&](const crustalSurface::CrustalSurfaceState& currentState,
                                          double& peakFelsicOut, double& peakTotalCrustOut,
                                          double& peakDamageOut) noexcept {
        peakFelsicOut = 0.0;
        peakTotalCrustOut = 0.0;
        peakDamageOut = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            if (direction.coordinateX > 0.7 && std::abs(direction.coordinateY) < 0.22 &&
                std::abs(direction.coordinateZ) < 0.25) {
                const double upperThickness = static_cast<double>(
                    currentState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex]);
                const double lowerThickness = static_cast<double>(
                    currentState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cellIndex]);
                peakFelsicOut = std::max(peakFelsicOut, upperThickness);
                peakTotalCrustOut = std::max(peakTotalCrustOut, upperThickness + lowerThickness);
                peakDamageOut = std::max(peakDamageOut, static_cast<double>(currentState.plasticDamage[cellIndex]));
            }
        }
    };
    const auto buildSignedBasalVelocities = [&](double signedSpeedMetersPerYear) {
        const double speedMetersPerSecond = signedSpeedMetersPerYear / chronology::secondsPerJulianYear;
        std::vector<core::Vector3Double> velocities(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            const double envelope = std::clamp(direction.coordinateX, 0.0, 1.0);
            velocities[cellIndex] = core::Vector3Double{
                0.0, speedMetersPerSecond * envelope * std::tanh(direction.coordinateY / 0.10), 0.0};
        }
        return velocities;
    };

    const double stepDurationSeconds = 2.0 * oneMillionYearsSeconds;
    const std::vector<double> gravity(cellCount, 9.81);
    const std::vector<double> asthenosphere(cellCount, 1.0e19);
    const std::vector<double> mantleTemperature(cellCount, 1500.0);
    const std::vector<double> mantleDensity(cellCount, 3300.0);
    const std::vector<double> zeroDynamic(cellCount, 0.0);
    const std::vector<double> unitKeelSurvival(cellCount, 1.0);

    const auto advanceStage = [&](crustalSurface::CrustalSurfaceState& targetState,
                                  const std::vector<core::Vector3Double>& basalVelocities, std::uint32_t steps,
                                  core::WorkQueue* workQueue) {
        for (std::uint32_t step = 0U; step < steps; ++step) {
            std::vector<double> thermalNegativeBuoyancy;
            const auto thinInputs =
                buildControlledThinShellInputs(surfaceGrid, lookup, targetState, stepDurationSeconds, basalVelocities,
                                               1.5e7, 2.0e22, 1.0e19, &thermalNegativeBuoyancy);
            const auto solved = crustalSurface::solveViscoPlasticPlateMotion(
                surfaceGrid, thinInputs, stepDurationSeconds, configuration, targetState, {}, workQueue);
            requireSimulationCondition(failures, solved.has_value(), "Experiment 6 plate solve succeeds");
            targetState.provenanceState.currentElapsedSeconds += stepDurationSeconds;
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
            static_cast<void>(crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup,
                                                                        stratigraphyInputs, stepDurationSeconds,
                                                                        configuration, targetState, workQueue));
        }
    };

    const double initialSeparationKilometers = computeSeparationKilometers(state);
    advanceStage(state, buildSignedBasalVelocities(-0.45), 6U, nullptr);
    const double collisionSeparationKilometers = computeSeparationKilometers(state);
    double collisionPeakFelsicMeters = 0.0;
    double collisionPeakTotalCrustMeters = 0.0;
    double collisionPeakDamage = 0.0;
    computeOrogenMetrics(state, collisionPeakFelsicMeters, collisionPeakTotalCrustMeters, collisionPeakDamage);
    const double collisionRetentionAlpha = computeSurfaceCohortRetentionFraction(state, cohortAlpha, expectedMassAlpha);
    const double collisionRetentionBeta = computeSurfaceCohortRetentionFraction(state, cohortBeta, expectedMassBeta);

    advanceStage(state, buildSignedBasalVelocities(0.0), 2U, nullptr);
    double relaxedPeakFelsicMeters = 0.0;
    double relaxedPeakTotalCrustMeters = 0.0;
    double relaxedPeakDamage = 0.0;
    computeOrogenMetrics(state, relaxedPeakFelsicMeters, relaxedPeakTotalCrustMeters, relaxedPeakDamage);

    auto riftedSingle = state;
    auto riftedFour = state;
    const auto riftingBasalVelocities = buildSignedBasalVelocities(+0.30);
    core::WorkQueue fourThreadQueue{4U};
    advanceStage(riftedSingle, riftingBasalVelocities, 6U, nullptr);
    advanceStage(riftedFour, riftingBasalVelocities, 6U, &fourThreadQueue);

    const double riftedSeparationKilometers = computeSeparationKilometers(riftedSingle);
    const double accountedAlpha =
        crustalSurface::computeCohortTotalAccountedMassKilograms(riftedSingle.provenanceState, cohortAlpha);
    const double accountedBeta =
        crustalSurface::computeCohortTotalAccountedMassKilograms(riftedSingle.provenanceState, cohortBeta);
    const double finalCohortRelativeError =
        std::max(std::abs(accountedAlpha - expectedMassAlpha) / std::max(expectedMassAlpha, 1.0),
                 std::abs(accountedBeta - expectedMassBeta) / std::max(expectedMassBeta, 1.0));
    const bool bitwiseParity = (riftedSingle == riftedFour);

    if (currentTest.verbose) {
        std::printf("[Exp 6 Collision->Relax->ReRift] sep=%.0f->%.0f->%.0f km | orogenPeakFelsic=%.0f m | "
                    "orogenPeakTotalCrust=%.0f m | sutureDmg(coll=%.3f relax=%.3f) | retention(A=%.3f B=%.3f) | "
                    "cohortErr=%.2e | 1T==4T:%d\n",
                    initialSeparationKilometers, collisionSeparationKilometers, riftedSeparationKilometers,
                    collisionPeakFelsicMeters, collisionPeakTotalCrustMeters, collisionPeakDamage, relaxedPeakDamage,
                    collisionRetentionAlpha, collisionRetentionBeta, finalCohortRelativeError, bitwiseParity ? 1 : 0);
    }

    // Under exact Mohr-Coulomb Anderson ratios without cratonic 2.5x yield double-boost (CEB-17) and true solved
    // continuum viscous dissipation 4*eta_eff*E^2 (CEB-22), colliding 28 km felsic passive margins thicken cleanly
    // above initial 28.0 km (~28.16 km felsic, ~35.9 km total orogen crust) with strong suture damage (D ~ 0.70).
    requireSimulationCondition(
        failures,
        collisionSeparationKilometers < initialSeparationKilometers - 150.0 && collisionPeakFelsicMeters > 28100.0 &&
            collisionPeakTotalCrustMeters > 35000.0 && collisionPeakDamage > 0.35 && relaxedPeakDamage > 0.25 &&
            collisionRetentionAlpha > 0.85 && collisionRetentionBeta > 0.85 &&
            riftedSeparationKilometers > collisionSeparationKilometers + 150.0 && finalCohortRelativeError < 1.0e-13 &&
            bitwiseParity,
        "Experiment 6: colliding passive-margin cohorts A and B shorten, thicken (> 28.1 km felsic above 28 km "
        "initial, > 35 km total orogen crust), preserve suture damage (D > 0.35) and dual provenance tags through "
        "relaxation, and re-rift cleanly with < 1e-13 provenance conservation and 1T == 4T bitwise parity");
}

} // namespace derivean::simulation::test::continentCycle
