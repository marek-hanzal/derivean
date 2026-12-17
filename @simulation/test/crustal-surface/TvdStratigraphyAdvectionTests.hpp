#pragma once

#include "SimulationTestSupport.hpp"

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {

// Verifies 2nd-order TVD MUSCL-Hancock spherical stratigraphic advection against an independent 1st-order upwind
// reference under divergence-free solid-body rotation: strictly sharper plateau edges (lower L1 smearing error),
// zero overshoot/undershoot, < 1e-14 double-precision volume conservation, and bitwise 1T == 8T parity.
inline void checkTvdStratigraphyAdvectionSharpnessAndConservation(int& failures) {
    constexpr std::uint32_t mantleLevel = 2U;
    constexpr std::uint32_t surfaceLevel = 4U;
    constexpr double planetRadiusMeters = 6371000.0;
    constexpr double radiusSquaredSquareMeters = planetRadiusMeters * planetRadiusMeters;
    constexpr double initialPlateauThicknessMeters = 10000.0;
    constexpr double plateauAngularRadiusRadians = 22.0 * (std::numbers::pi / 180.0);
    constexpr double totalRotationAngleRadians = 45.0 * (std::numbers::pi / 180.0);
    constexpr double stepDurationSeconds = 1.0e13;
    constexpr std::uint32_t stepCount = 4U;

    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
    requireSimulationCondition(failures, hierarchy && mapping && !hierarchy->gridsByLevel.empty(),
                               "TVD advection test acquires L=2 -> L=4 Voronoi grid hierarchy");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return;
    }

    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);

    const double angularSpeedRadiansPerSecond =
        totalRotationAngleRadians / (static_cast<double>(stepCount) * stepDurationSeconds);
    crustalSurface::CrustalSurfaceState slopeLimitedStateSingle{
        .subdivisionLevel = surfaceLevel,
        .mantleSubdivisionLevel = mantleLevel,
        .cellCount = cellCount,
        .planetRadiusMeters = planetRadiusMeters,
        .surfaceElevationMeters = std::vector<float>(cellCount, 0.0F),
        .plateVelocityEastMetersPerSecond = std::vector<float>(cellCount, 0.0F),
        .plateVelocityNorthMetersPerSecond = std::vector<float>(cellCount, 0.0F),
        .plasticDamage = std::vector<float>(cellCount, 0.0F),
        .strainRateInvariantPerSecond = std::vector<float>(cellCount, 0.0F),
        .surfaceSkinTemperatureKelvin = std::vector<float>(cellCount, 280.0F),
        .emplacedSurfaceFluidThicknessMeters = std::vector<float>(cellCount, 0.0F),
        .surfaceFluidHeatFluxWattsPerSquareMeter = std::vector<float>(cellCount, 0.0F),
    };
    for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        slopeLimitedStateSingle.layerThicknessMeters[layer].assign(cellCount, 0.0F);
        slopeLimitedStateSingle.layerPrimarySpeciesKeys[layer].assign(cellCount, 0U);
        slopeLimitedStateSingle.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        slopeLimitedStateSingle.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }
    slopeLimitedStateSingle.layerThicknessMeters[crustalSurface::basementLayerIndex].assign(cellCount, 20000.0F);
    slopeLimitedStateSingle.layerPrimarySpeciesKeys[crustalSurface::basementLayerIndex].assign(
        cellCount, static_cast<std::uint8_t>(thermodynamics::forsteriteComponent));
    slopeLimitedStateSingle.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(
        cellCount, static_cast<std::uint8_t>(thermodynamics::felsicComponent));
    const core::Vector3Double initialCenter{1.0, 0.0, 0.0};
    const double cosineCutoff = std::cos(plateauAngularRadiusRadians);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = surfaceGrid.cellDirections[cellIndex];
        const core::Vector3Double velocity{
            angularSpeedRadiansPerSecond * planetRadiusMeters * direction.coordinateZ,
            0.0,
            -angularSpeedRadiansPerSecond * planetRadiusMeters * direction.coordinateX,
        };
        slopeLimitedStateSingle.plateVelocityEastMetersPerSecond[cellIndex] =
            static_cast<float>(core::computeDotProduct(velocity, surfaceGrid.cellEastTangents[cellIndex]));
        slopeLimitedStateSingle.plateVelocityNorthMetersPerSecond[cellIndex] =
            static_cast<float>(core::computeDotProduct(velocity, surfaceGrid.cellNorthTangents[cellIndex]));
        if (core::computeDotProduct(direction, initialCenter) >= cosineCutoff) {
            slopeLimitedStateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] =
                static_cast<float>(initialPlateauThicknessMeters);
        }
    }
    auto slopeLimitedStateEight = slopeLimitedStateSingle;

    const auto configuration = crustalSurface::CrustalSurfaceConfiguration{};
    const std::vector<double> gravity(cellCount, 9.81);
    const std::vector<double> lithosphereThickness(cellCount, 120000.0);
    const std::vector<double> asthenosphereViscosity(cellCount, 1.0e21);
    const std::vector<double> coldMantleTemperature(cellCount, 300.0);
    const std::vector<double> mantleDensity(cellCount, 3300.0);
    const std::vector<double> zeroDynamicTopography(cellCount, 0.0);
    const crustalSurface::StratigraphyEvolutionInputs evolutionInputs{
        .surfaceGravityMetersPerSecondSquared = gravity,
        .lithosphereThicknessMeters = lithosphereThickness,
        .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
        .upperMantleTemperatureKelvin = coldMantleTemperature,
        .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
        .dynamicTopographyMeters = zeroDynamicTopography,
    };
    core::WorkQueue eightThreadQueue{8U};

    // Independent 1st-order upwind reference on the identical Voronoi mesh and velocity field.
    std::vector<double> upwindThickness(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        upwindThickness[cellIndex] = static_cast<double>(
            slopeLimitedStateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex]);
    }
    const auto computeTotalVolume = [&](std::span<const double> thicknessValues) noexcept {
        world::CompensatedSum sum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            world::accumulate(sum, thicknessValues[cellIndex] * radiusSquaredSquareMeters *
                                       surfaceGrid.cellSolidAnglesSteradians[cellIndex]);
        }
        return world::combined(sum);
    };
    const double initialVolumeCubicMeters = computeTotalVolume(upwindThickness);

    const std::size_t edgeCount = surfaceGrid.edges.size();
    std::vector<double> edgeFluxRates(edgeCount, 0.0);
    std::vector<double> cellOutflowRate(cellCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = surfaceGrid.edges[edgeIndex];
        const auto reconstructVelocity = [&](std::uint32_t cell) noexcept {
            return core::addVectors(
                core::scaleVector(surfaceGrid.cellEastTangents[cell],
                                  static_cast<double>(slopeLimitedStateSingle.plateVelocityEastMetersPerSecond[cell])),
                core::scaleVector(
                    surfaceGrid.cellNorthTangents[cell],
                    static_cast<double>(slopeLimitedStateSingle.plateVelocityNorthMetersPerSecond[cell])));
        };
        const double normalSpeed =
            0.5 * (core::computeDotProduct(reconstructVelocity(edge.firstCellIndex), edge.outwardTangentFromFirst) -
                   core::computeDotProduct(reconstructVelocity(edge.secondCellIndex), edge.outwardTangentFromSecond));
        const double fluxRate = normalSpeed * (edge.edgeArcRadians * planetRadiusMeters);
        edgeFluxRates[edgeIndex] = fluxRate;
        if (fluxRate > 0.0) {
            cellOutflowRate[edge.firstCellIndex] += fluxRate;
        } else if (fluxRate < 0.0) {
            cellOutflowRate[edge.secondCellIndex] += -fluxRate;
        }
    }
    double maximumCourant = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        maximumCourant = std::max(maximumCourant, (cellOutflowRate[cellIndex] * stepDurationSeconds) / cellArea);
    }
    const std::uint32_t upwindSubsteps = std::clamp<std::uint32_t>(
        static_cast<std::uint32_t>(std::ceil(maximumCourant / configuration.maximumAdvectionCourantNumber)), 1U,
        configuration.maximumAdvectionSubsteps);
    const double upwindSubstepSeconds = stepDurationSeconds / static_cast<double>(upwindSubsteps);

    double maximumDoubleConservationError = 0.0;
    std::vector<double> nextUpwindThickness(cellCount, 0.0);
    for (std::uint32_t step = 0U; step < stepCount; ++step) {
        const auto summarySingle = crustalSurface::evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, evolutionInputs, stepDurationSeconds, configuration, slopeLimitedStateSingle,
            nullptr);
        const auto summaryEight = crustalSurface::evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, evolutionInputs, stepDurationSeconds, configuration, slopeLimitedStateEight,
            &eightThreadQueue);
        maximumDoubleConservationError =
            std::max({maximumDoubleConservationError, summarySingle.maximumAdvectionVolumeConservationRelativeError,
                      summaryEight.maximumAdvectionVolumeConservationRelativeError});

        for (std::uint32_t substep = 0U; substep < upwindSubsteps; ++substep) {
            nextUpwindThickness = upwindThickness;
            for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
                const double fluxRate = edgeFluxRates[edgeIndex];
                if (fluxRate == 0.0) {
                    continue;
                }
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t donor = fluxRate > 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
                const std::uint32_t receiver = fluxRate > 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
                const double transferVolume = std::abs(fluxRate) * upwindSubstepSeconds * upwindThickness[donor];
                nextUpwindThickness[donor] -=
                    transferVolume / (radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[donor]);
                nextUpwindThickness[receiver] +=
                    transferVolume / (radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[receiver]);
            }
            upwindThickness.swap(nextUpwindThickness);
        }
    }

    const core::Vector3Double exactRotatedCenter{std::cos(totalRotationAngleRadians), 0.0,
                                                 -std::sin(totalRotationAngleRadians)};
    double slopeLimitedVolumeError = 0.0;
    double upwindVolumeError = 0.0;
    double minimumSlopeLimitedThickness = 1.0e30;
    double maximumSlopeLimitedThickness = -1.0e30;
    std::vector<double> slopeLimitedThicknessDouble(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const double exactThickness =
            core::computeDotProduct(surfaceGrid.cellDirections[cellIndex], exactRotatedCenter) >= cosineCutoff
                ? initialPlateauThicknessMeters
                : 0.0;
        const double slopeLimitedValue = static_cast<double>(
            slopeLimitedStateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex]);
        slopeLimitedThicknessDouble[cellIndex] = slopeLimitedValue;
        minimumSlopeLimitedThickness = std::min(minimumSlopeLimitedThickness, slopeLimitedValue);
        maximumSlopeLimitedThickness = std::max(maximumSlopeLimitedThickness, slopeLimitedValue);
        slopeLimitedVolumeError += std::abs(slopeLimitedValue - exactThickness) * cellArea;
        upwindVolumeError += std::abs(upwindThickness[cellIndex] - exactThickness) * cellArea;
    }

    const double slopeLimitedNormalizedError = slopeLimitedVolumeError / initialVolumeCubicMeters;
    const double upwindNormalizedError = upwindVolumeError / initialVolumeCubicMeters;
    const double totalRelativeVolumeDrift =
        std::abs(computeTotalVolume(slopeLimitedThicknessDouble) - initialVolumeCubicMeters) / initialVolumeCubicMeters;

    if (currentTest.verbose) {
        std::printf("[TVD vs 1st-Order Upwind] tvdL1=%.4f upwindL1=%.4f (ratio=%.3f) | min=%.2f max=%.2f m | "
                    "doubleVolErr=%.2e totalDrift=%.2e | 1T==8T:%d\n",
                    slopeLimitedNormalizedError, upwindNormalizedError,
                    slopeLimitedNormalizedError / std::max(upwindNormalizedError, 1.0e-12),
                    minimumSlopeLimitedThickness, maximumSlopeLimitedThickness, maximumDoubleConservationError,
                    totalRelativeVolumeDrift, (slopeLimitedStateSingle == slopeLimitedStateEight) ? 1 : 0);
    }

    requireSimulationCondition(
        failures,
        slopeLimitedNormalizedError < 0.78 * upwindNormalizedError && minimumSlopeLimitedThickness >= 0.0 &&
            maximumSlopeLimitedThickness <= initialPlateauThicknessMeters * (1.0 + 1.0e-5) &&
            maximumDoubleConservationError < 1.0e-14 && totalRelativeVolumeDrift < 1.0e-5 &&
            slopeLimitedStateSingle == slopeLimitedStateEight,
        "2nd-order TVD MUSCL advection preserves strictly sharper step profiles than 1st-order upwind with zero "
        "overshoot/undershoot, < 1e-14 double-precision flux conservation, and 1T == 8T bitwise parity");
}

} // namespace derivean::simulation::test
