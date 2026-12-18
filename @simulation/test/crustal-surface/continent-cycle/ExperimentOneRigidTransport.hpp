#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/FluxCorrectedAdvectionContractTests.hpp"
#include "crustal-surface/continent-cycle/ContinentCycleFixture.hpp"

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test::continentCycle {

// Experiment 1 (Astra Chapter 9): Rigid Transport Without Deformation.
// Verifies block35km + depletedKeel + boundWater survive 30 Myr (15+15 Myr) pole/pentagon-crossing rigid rotation
// with zero overshoot, < 1e-13 pre-float FCT conservation, and 1T == 4T bitwise parity.
inline void runExperimentOneRigidTransportWithoutDeformation(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(5U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(3U, 5U);
    requireSimulationCondition(failures, hierarchy && mapping && !hierarchy->gridsByLevel.empty(),
                               "Experiment 1 acquires L=3 -> L=5 Voronoi hierarchy");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double radiusSquared = defaultPlanetRadiusMeters * defaultPlanetRadiusMeters;

    auto stateSingle = makeControlledSurfaceState(surfaceGrid, 3U, defaultPlanetRadiusMeters);
    const core::Vector3Double northPole{0.0, 0.0, 1.0};
    constexpr double blockThicknessMeters = 35000.0;
    constexpr double keelThicknessMeters = 60000.0;
    constexpr double waterDensityKilogramsPerSquareMeter = 1500.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double arcMeters = computeGreatCircleDistanceMeters(surfaceGrid.cellDirections[cellIndex], northPole,
                                                                  defaultPlanetRadiusMeters);
        if (arcMeters <= 900'000.0) {
            stateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] =
                static_cast<float>(blockThicknessMeters);
            stateSingle.depletedMantleKeelThicknessMeters[cellIndex] = static_cast<float>(keelThicknessMeters);
            stateSingle.layerBoundWaterMassPerSquareMeter[crustalSurface::lowerCrustLayerIndex][cellIndex] =
                static_cast<float>(waterDensityKilogramsPerSquareMeter);
        } else if (arcMeters <= 1'600'000.0) {
            stateSingle.layerBoundWaterMassPerSquareMeter[crustalSurface::lowerCrustLayerIndex][cellIndex] =
                static_cast<float>(waterDensityKilogramsPerSquareMeter);
        }
    }
    auto stateFour = stateSingle;

    const auto computeKeelVolume = [&](const crustalSurface::CrustalSurfaceState& state) noexcept {
        world::CompensatedSum sum{};
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            world::accumulate(sum, radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell] *
                                       static_cast<double>(state.depletedMantleKeelThicknessMeters[cell]));
        }
        return world::combined(sum);
    };

    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    const double initialFelsicMass = computeTotalLayerSpeciesMassKilograms(surfaceGrid, lookup, stateSingle, felsicKey);
    const double initialKeelVolume = computeKeelVolume(stateSingle);
    const double initialWaterMass = computeTotalBoundWaterMassKilograms(surfaceGrid, stateSingle);

    const double angularSpeed = (0.03 / chronology::secondsPerJulianYear) / defaultPlanetRadiusMeters;
    const core::Vector3Double forwardAngularVelocity{0.0, angularSpeed, 0.0};
    double maximumDivergence = 0.0;
    const std::vector<double> forwardEdgeSpeeds = detail::buildExactRigidRotationEdgeNormalSpeeds(
        surfaceGrid, defaultPlanetRadiusMeters, forwardAngularVelocity, maximumDivergence);
    std::vector<double> reverseEdgeSpeeds(forwardEdgeSpeeds.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < forwardEdgeSpeeds.size(); ++edgeIndex) {
        reverseEdgeSpeeds[edgeIndex] = -forwardEdgeSpeeds[edgeIndex];
    }

    const std::vector<double> gravity(cellCount, 9.81);
    const std::vector<double> lithosphere(cellCount, 100000.0);
    const std::vector<double> asthenosphere(cellCount, 1.0e20);
    const std::vector<double> coldMantleTemperature(cellCount, 1100.0);
    const std::vector<double> mantleDensity(cellCount, 3300.0);
    const std::vector<double> zeroDynamic(cellCount, 0.0);
    const std::vector<double> fullKeelSurvival(cellCount, 1.0);
    const crustalSurface::CrustalSurfaceConfiguration configuration{};
    core::WorkQueue fourThreadQueue{4U};

    double maximumFluxConservationError = 0.0;
    for (std::uint32_t leg = 0U; leg < 2U; ++leg) {
        const crustalSurface::StratigraphyEvolutionInputs inputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = coldMantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .localThermalKeelSurvivalFactors = fullKeelSurvival,
            .edgeNormalSpeedsMetersPerSecondOverride = (leg == 0U) ? forwardEdgeSpeeds : reverseEdgeSpeeds,
        };
        const auto singleSummary = crustalSurface::evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, inputs, 15.0 * oneMillionYearsSeconds, configuration, stateSingle, nullptr);
        const auto fourSummary = crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, inputs,
                                                                           15.0 * oneMillionYearsSeconds, configuration,
                                                                           stateFour, &fourThreadQueue);
        maximumFluxConservationError =
            std::max({maximumFluxConservationError, singleSummary.maximumAdvectionVolumeConservationRelativeError,
                      fourSummary.maximumAdvectionVolumeConservationRelativeError});
    }

    const double finalFelsicMass = computeTotalLayerSpeciesMassKilograms(surfaceGrid, lookup, stateSingle, felsicKey);
    const double finalKeelVolume = computeKeelVolume(stateSingle);
    const double finalWaterMass = computeTotalBoundWaterMassKilograms(surfaceGrid, stateSingle);
    const double felsicDrift = std::abs(finalFelsicMass - initialFelsicMass) / std::max(initialFelsicMass, 1.0);
    const double keelDrift = std::abs(finalKeelVolume - initialKeelVolume) / std::max(initialKeelVolume, 1.0);
    const double waterDrift = std::abs(finalWaterMass - initialWaterMass) / std::max(initialWaterMass, 1.0);

    const float minimumFelsic =
        *std::ranges::min_element(stateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]);
    const float maximumFelsic =
        *std::ranges::max_element(stateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]);
    const float minimumKeel = *std::ranges::min_element(stateSingle.depletedMantleKeelThicknessMeters);
    const float maximumKeel = *std::ranges::max_element(stateSingle.depletedMantleKeelThicknessMeters);
    const float minimumWater =
        *std::ranges::min_element(stateSingle.layerBoundWaterMassPerSquareMeter[crustalSurface::lowerCrustLayerIndex]);
    const float maximumWater =
        *std::ranges::max_element(stateSingle.layerBoundWaterMassPerSquareMeter[crustalSurface::lowerCrustLayerIndex]);
    const bool bitwiseParity = (stateSingle == stateFour);

    if (currentTest.verbose) {
        std::printf("[Exp 1 Rigid Transport] fluxErr=%.2e | drift(felsic=%.2e keel=%.2e water=%.2e) | "
                    "peaks(felsic=%.1f m keel=%.1f m water=%.2f kg/m2) | 1T==4T:%d\n",
                    maximumFluxConservationError, felsicDrift, keelDrift, waterDrift, maximumFelsic, maximumKeel,
                    maximumWater, bitwiseParity ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        maximumDivergence < 1.0e-14 && maximumFluxConservationError < 1.0e-13 && felsicDrift < 1.0e-5 &&
            keelDrift < 1.0e-5 && waterDrift < 1.0e-5 && minimumFelsic >= 0.0F && maximumFelsic <= 35000.1F &&
            maximumFelsic >= 34300.0F && minimumKeel >= 0.0F && maximumKeel <= 60000.1F && maximumKeel >= 58800.0F &&
            minimumWater >= 0.0F && maximumWater <= 1500.1F && maximumWater >= 1470.0F && bitwiseParity,
        "Experiment 1: block35km + depletedKeel + boundWater survive 30 Myr pole/pentagon rigid rotation with zero "
        "overshoot, < 1e-13 flux conservation, and 1T == 4T bitwise parity");
}

} // namespace derivean::simulation::test::continentCycle
