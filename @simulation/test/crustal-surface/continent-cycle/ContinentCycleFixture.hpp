#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/constant/CratonicKeelConstants.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalHydrationHelpers.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::test::continentCycle {

inline constexpr double defaultPlanetRadiusMeters = 6'371'000.0;
inline constexpr double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;

[[nodiscard]] inline crustalSurface::CrustalSurfaceState makeControlledSurfaceState(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::uint32_t mantleLevel,
    double planetRadiusMeters = defaultPlanetRadiusMeters) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto mantleKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent);
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);

    crustalSurface::CrustalSurfaceState state{};
    state.subdivisionLevel = surfaceGrid.subdivisionLevel;
    state.mantleSubdivisionLevel = mantleLevel;
    state.cellCount = cellCount;
    state.planetRadiusMeters = planetRadiusMeters;
    for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        state.layerThicknessMeters[layer].assign(cellCount, 0.0F);
        state.layerPrimarySpeciesKeys[layer].assign(cellCount, mantleKey);
        state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        state.layerBoundWaterMassPerSquareMeter[layer].assign(cellCount, 0.0F);
    }
    state.layerThicknessMeters[crustalSurface::basementLayerIndex].assign(cellCount, 20000.0F);
    state.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(cellCount, basaltKey);
    state.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
    state.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex].assign(cellCount, basaltKey);
    state.surfaceElevationMeters.assign(cellCount, 0.0F);
    state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
    state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
    state.plasticDamage.assign(cellCount, 0.0F);
    state.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
    state.surfaceSkinTemperatureKelvin.assign(cellCount, 270.0F);
    state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);
    state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
    state.thermalLithosphereThicknessMeters.assign(cellCount, 40000.0F);
    state.depletedMantleKeelThicknessMeters.assign(cellCount, 0.0F);
    state.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(cellCount, 0.0F);
    state.subductedSlabPullDirectionEast.assign(cellCount, 0.0F);
    state.subductedSlabPullDirectionNorth.assign(cellCount, 0.0F);
    return state;
}

[[nodiscard]] inline double computeGreatCircleDistanceMeters(const core::Vector3Double& firstDirection,
                                                             const core::Vector3Double& secondDirection,
                                                             double planetRadiusMeters) noexcept {
    const double cosineAngle = std::clamp(core::computeDotProduct(firstDirection, secondDirection), -1.0, 1.0);
    return planetRadiusMeters * std::acos(cosineAngle);
}

[[nodiscard]] inline double computeTotalLayerSpeciesMassKilograms(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const crustalSurface::SpeciesPropertyLookup& lookup,
    const crustalSurface::CrustalSurfaceState& state, std::uint8_t targetSpeciesKey) noexcept {
    const double radiusSquared = state.planetRadiusMeters * state.planetRadiusMeters;
    const double targetDensity = crustalSurface::speciesReferenceDensity(lookup, targetSpeciesKey);
    world::CompensatedSum massSum{};
    std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey> entries{};
    for (std::uint32_t cellIndex = 0U; cellIndex < state.cellCount; ++cellIndex) {
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        for (std::uint32_t layerIndex = crustalSurface::lowerCrustLayerIndex;
             layerIndex < crustalSurface::crustalStratigraphyLayerCount; ++layerIndex) {
            if (!(state.layerThicknessMeters[layerIndex][cellIndex] > 0.0F)) {
                continue;
            }
            const std::uint32_t entryCount =
                crustalSurface::readLayerSpeciesThicknesses(state, layerIndex, cellIndex, entries);
            for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
                if (entries[slot].speciesKey == targetSpeciesKey && entries[slot].thicknessMeters > 0.0) {
                    world::accumulate(massSum, entries[slot].thicknessMeters * cellArea * targetDensity);
                }
            }
        }
    }
    return world::combined(massSum);
}

[[nodiscard]] inline double computeTotalBoundWaterMassKilograms(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const crustalSurface::CrustalSurfaceState& state) noexcept {
    if (!crustalSurface::hasInitializedLayerBoundWaterStorage(state, state.cellCount)) {
        return 0.0;
    }
    const double radiusSquared = state.planetRadiusMeters * state.planetRadiusMeters;
    world::CompensatedSum waterSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < state.cellCount; ++cellIndex) {
        const double waterPerArea = crustalSurface::computeCellTotalBoundWaterMassPerSquareMeter(state, cellIndex);
        if (waterPerArea > 0.0) {
            world::accumulate(waterSum,
                              waterPerArea * radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex]);
        }
    }
    return world::combined(waterSum);
}

[[nodiscard]] inline core::Vector3Double computeCohortCentroidDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const crustalSurface::CrustalProvenanceState& provenance, std::uint32_t cohortIdentifier) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cohortIdentifier >= provenance.cohortCount || provenance.cellCount != cellCount) {
        return core::Vector3Double{1.0, 0.0, 0.0};
    }
    world::CompensatedSum sumCoordinateX{};
    world::CompensatedSum sumCoordinateY{};
    world::CompensatedSum sumCoordinateZ{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cohortMass =
            crustalSurface::computeCellTotalCohortMassKilograms(provenance, cohortIdentifier, cellIndex);
        if (cohortMass > 0.0) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            world::accumulate(sumCoordinateX, cohortMass * direction.coordinateX);
            world::accumulate(sumCoordinateY, cohortMass * direction.coordinateY);
            world::accumulate(sumCoordinateZ, cohortMass * direction.coordinateZ);
        }
    }
    const core::Vector3Double vectorSum{world::combined(sumCoordinateX), world::combined(sumCoordinateY),
                                        world::combined(sumCoordinateZ)};
    const double vectorLength = core::computeVectorLength(vectorSum);
    return vectorLength > 0.0 ? core::scaleVector(vectorSum, 1.0 / vectorLength) : core::Vector3Double{1.0, 0.0, 0.0};
}

// Builds physically self-consistent ThinShellCellInputs directly from CrustalSurfaceState (incorporating Jordan
// harzburgite keel rigidity/isopycnic buoyancy, thermal lithospheric ridge-push potential, and persistent trench
// slab pull) for controlled thin-shell continent-cycle experiments.
[[nodiscard]] inline crustalSurface::ThinShellCellInputs buildControlledThinShellInputs(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const crustalSurface::SpeciesPropertyLookup& lookup,
    const crustalSurface::CrustalSurfaceState& state, double stepDurationSeconds,
    const std::vector<core::Vector3Double>& basalVelocitiesThreeDimensional, double baseIntactYieldPascals = 1.5e7,
    double baseIntactCreepPascalSeconds = 2.0e22, double asthenosphereViscosityPascalSeconds = 1.0e19,
    std::vector<double>* thermalNegativeBuoyancyMassOut = nullptr) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    constexpr double mantleDensity = 3300.0;
    constexpr double surfaceGravity = 9.81;
    constexpr double mantleThermalExpansion = 3.0e-5;
    constexpr double solidLithosphereBaseTemperature = 1550.0;

    crustalSurface::ThinShellCellInputs inputs{};
    inputs.basalDragCoefficientsPascalSecondsPerMeter.assign(cellCount, asthenosphereViscosityPascalSeconds / 1.0e5);
    inputs.basalMantleVelocityEastMetersPerSecond.assign(cellCount, 0.0);
    inputs.basalMantleVelocityNorthMetersPerSecond.assign(cellCount, 0.0);
    inputs.lithosphereThicknessMeters.resize(cellCount, 40000.0);
    inputs.intactCreepViscosityPascalSeconds.resize(cellCount, baseIntactCreepPascalSeconds);
    inputs.intactYieldStressPascals.resize(cellCount, baseIntactYieldPascals);
    inputs.asthenosphereViscosityPascalSeconds.assign(cellCount, asthenosphereViscosityPascalSeconds);
    inputs.fluidMobilityFactors.assign(cellCount, 0.0);
    inputs.crustalThicknessMeters.resize(cellCount, 0.0);
    inputs.crustalDensityKilogramsPerCubicMeter.resize(cellCount, mantleDensity);
    inputs.upperMantleDensityKilogramsPerCubicMeter.assign(cellCount, mantleDensity);
    inputs.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
    inputs.thermalLithospherePotentialNewtonsPerMeter.assign(cellCount, 0.0);
    inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(cellCount, 0.0);
    inputs.subductedSlabPullDirectionEast.assign(cellCount, 0.0);
    inputs.subductedSlabPullDirectionNorth.assign(cellCount, 0.0);
    inputs.surfaceElevationMeters.resize(cellCount, 0.0);
    inputs.surfaceGravityMetersPerSecondSquared.assign(cellCount, surfaceGravity);
    inputs.midLithosphereTemperatureKelvin.assign(cellCount, 900.0);
    inputs.freeSurfaceStabilizationDurationSeconds = stepDurationSeconds;
    if (thermalNegativeBuoyancyMassOut != nullptr) {
        thermalNegativeBuoyancyMassOut->assign(cellCount, 0.0);
    }

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (cellIndex < basalVelocitiesThreeDimensional.size()) {
            const core::Vector3Double tangentBasal = core::projectOntoTangentPlane(
                basalVelocitiesThreeDimensional[cellIndex], surfaceGrid.cellDirections[cellIndex]);
            inputs.basalMantleVelocityEastMetersPerSecond[cellIndex] =
                core::computeDotProduct(tangentBasal, surfaceGrid.cellEastTangents[cellIndex]);
            inputs.basalMantleVelocityNorthMetersPerSecond[cellIndex] =
                core::computeDotProduct(tangentBasal, surfaceGrid.cellNorthTangents[cellIndex]);
        }
        double totalCrustThickness = 0.0;
        double totalCrustMass = 0.0;
        for (std::uint32_t layerIndex = crustalSurface::lowerCrustLayerIndex;
             layerIndex < crustalSurface::crustalStratigraphyLayerCount; ++layerIndex) {
            const double thickness =
                std::max(static_cast<double>(state.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
            if (thickness > 0.0) {
                totalCrustThickness += thickness;
                totalCrustMass += thickness * crustalSurface::computeLayerDensityKilogramsPerCubicMeter(
                                                  state, lookup, layerIndex, cellIndex);
            }
        }
        inputs.crustalThicknessMeters[cellIndex] = totalCrustThickness;
        inputs.crustalDensityKilogramsPerCubicMeter[cellIndex] =
            totalCrustThickness > 0.0 ? (totalCrustMass / totalCrustThickness) : mantleDensity;
        inputs.surfaceElevationMeters[cellIndex] =
            std::max(0.0, totalCrustThickness - (totalCrustMass / mantleDensity));

        const double thermalThickness =
            std::max(static_cast<double>(state.thermalLithosphereThicknessMeters[cellIndex]), 1000.0);
        const double keelThickness = std::clamp(static_cast<double>(state.depletedMantleKeelThicknessMeters[cellIndex]),
                                                0.0, crustalSurface::maximumDepletedMantleKeelThicknessMeters);
        const double rawKeelProgress =
            std::clamp(keelThickness / crustalSurface::matureDepletedKeelThicknessMeters, 0.0, 1.0);
        const double keelFactor = rawKeelProgress * rawKeelProgress * (3.0 - 2.0 * rawKeelProgress);
        const double mechanicalLithosphereThickness = std::max(thermalThickness + keelThickness, totalCrustThickness);
        // Scale synthetic depth-averaged Byerlee yield stress proportionally to overburden thickness H_lith / H_th
        // (matching [0, H_lith] depth integration in PopulateThinShellInputs without any 2.5x keel double-boost).
        inputs.intactYieldStressPascals[cellIndex] =
            baseIntactYieldPascals * (mechanicalLithosphereThickness / thermalThickness);
        inputs.intactCreepViscosityPascalSeconds[cellIndex] = std::min(
            baseIntactCreepPascalSeconds * std::exp(crustalSurface::cratonicCreepViscosityLogarithmBoost * keelFactor),
            1.0e5 * asthenosphereViscosityPascalSeconds);
        inputs.lithosphereThicknessMeters[cellIndex] = mechanicalLithosphereThickness;

        const double skinTemperature =
            std::max(static_cast<double>(state.surfaceSkinTemperatureKelvin[cellIndex]), 100.0);
        const double thermalDeficitKelvin = 0.5 * std::max(0.0, solidLithosphereBaseTemperature - skinTemperature);
        const double rawThermalNegativeBuoyancy =
            mantleDensity * mantleThermalExpansion * thermalDeficitKelvin * thermalThickness;
        const double keelChemicalBuoyancy =
            crustalSurface::depletedHarzburgiteDensityDeficitKilogramsPerCubicMeter * keelThickness;
        const double netThermalNegativeBuoyancy = std::max(0.0, rawThermalNegativeBuoyancy - keelChemicalBuoyancy);
        inputs.thermalLithospherePotentialNewtonsPerMeter[cellIndex] =
            (1.0 / 3.0) * surfaceGravity * thermalThickness * netThermalNegativeBuoyancy;
        if (thermalNegativeBuoyancyMassOut != nullptr) {
            (*thermalNegativeBuoyancyMassOut)[cellIndex] = netThermalNegativeBuoyancy;
        }
        inputs.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex] =
            std::max(static_cast<double>(state.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex]), 0.0);
        inputs.subductedSlabPullDirectionEast[cellIndex] =
            static_cast<double>(state.subductedSlabPullDirectionEast[cellIndex]);
        inputs.subductedSlabPullDirectionNorth[cellIndex] =
            static_cast<double>(state.subductedSlabPullDirectionNorth[cellIndex]);
    }
    return inputs;
}

} // namespace derivean::simulation::test::continentCycle
