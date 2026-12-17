// Cohesive authoritative flow column interpolator & pending-fluid EOS binder (~335 lines).
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"

#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/common.hpp>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] const simulation::crustalSurface::PendingMobileSurfaceFluidCell* findPendingSurfaceFluidCell(
    const simulation::crustalSurface::PendingMobileSurfaceFluidInventory& inventory, std::uint32_t cellIndex,
    std::size_t& slotOut) noexcept {
    const auto& cells = inventory.cells;
    if (cells.empty()) {
        return nullptr;
    }
    const auto iterator = std::ranges::lower_bound(
        cells, cellIndex, {}, &simulation::crustalSurface::PendingMobileSurfaceFluidCell::cellIndex);
    if (iterator != cells.end() && iterator->cellIndex == cellIndex) {
        slotOut = static_cast<std::size_t>(iterator - cells.begin());
        return &(*iterator);
    }
    for (std::size_t index = 0U; index < cells.size(); ++index) {
        if (cells[index].cellIndex == cellIndex) {
            slotOut = index;
            return &cells[index];
        }
    }
    return nullptr;
}

void applyPendingSurfaceFluidEosProperties(
    const simulation::crustalSurface::PendingMobileSurfaceFluidInventory& inventory, std::size_t slotIndex,
    const simulation::crustalSurface::PendingMobileSurfaceFluidCell& pendingCell,
    AuthoritativeFlowColumnData& interpolatedInOut) noexcept {
    if (pendingCell.solidusTemperatureKelvin > 0.0 &&
        pendingCell.liquidusTemperatureKelvin > pendingCell.solidusTemperatureKelvin) {
        interpolatedInOut.mixture.firstMeltSolidusTemperatureKelvin = pendingCell.solidusTemperatureKelvin;
        interpolatedInOut.mixture.massWeightedSolidusTemperatureKelvin = pendingCell.solidusTemperatureKelvin;
        interpolatedInOut.mixture.liquidusTemperatureKelvin = pendingCell.liquidusTemperatureKelvin;
    }
    if (pendingCell.fluidDensityKilogramsPerCubicMeter > 0.0) {
        interpolatedInOut.mixture.densityKilogramsPerCubicMeter = pendingCell.fluidDensityKilogramsPerCubicMeter;
    }
    if (pendingCell.specificHeatCapacityJoulesPerKilogramKelvin > 0.0) {
        interpolatedInOut.mixture.specificHeatCapacityJoulesPerKilogramKelvin =
            pendingCell.specificHeatCapacityJoulesPerKilogramKelvin;
    }
    if (pendingCell.latentHeatOfFusionJoulesPerKilogram >= 0.0) {
        interpolatedInOut.mixture.latentHeatOfFusionJoulesPerKilogram = pendingCell.latentHeatOfFusionJoulesPerKilogram;
    }
    if (pendingCell.lockupCrystalFraction > 0.05 && pendingCell.lockupCrystalFraction < 0.95) {
        interpolatedInOut.mixture.meltPercolationThreshold =
            std::clamp(1.0 - pendingCell.lockupCrystalFraction, 0.05, 0.95);
    }
    if (pendingCell.thermalEmissivity > 0.05 && pendingCell.thermalEmissivity <= 1.0) {
        interpolatedInOut.mixture.surfaceEmissivity = pendingCell.thermalEmissivity;
    }
    if (std::isfinite(pendingCell.naturalLogLiquidViscosityPascalSeconds)) {
        const double liquidViscosity =
            std::exp(std::clamp(pendingCell.naturalLogLiquidViscosityPascalSeconds, -12.0, 20.0));
        if (std::isfinite(liquidViscosity) && liquidViscosity > 0.0) {
            interpolatedInOut.mixture.liquidViscosityPascalSeconds = liquidViscosity;
        }
    }

    if (slotIndex + 1U < inventory.speciesEntryOffsets.size()) {
        const std::uint32_t beginOffset = inventory.speciesEntryOffsets[slotIndex];
        const std::uint32_t endOffset = inventory.speciesEntryOffsets[slotIndex + 1U];
        if (endOffset > beginOffset && endOffset <= inventory.speciesEntries.size()) {
            const auto laws = simulation::thermodynamics::defaultComponentLaws();
            double thicknessSum = 0.0;
            double ironThickness = 0.0;
            double weightedConductivity = 0.0;
            double weightedAlbedo = 0.0;
            glm::vec3 weightedMatteRgb{0.0f, 0.0f, 0.0f};
            for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
                const auto& entry = inventory.speciesEntries[entryIndex];
                if (entry.speciesKey == 0U || !(entry.thicknessMeters > 0.0)) {
                    continue;
                }
                if (const auto* equation =
                        simulation::thermodynamics::findMaterialEquationOfState(laws, entry.speciesKey);
                    equation != nullptr) {
                    thicknessSum += entry.thicknessMeters;
                    if (entry.speciesKey == simulation::thermodynamics::ironComponent) {
                        ironThickness += entry.thicknessMeters;
                    }
                    weightedConductivity += entry.thicknessMeters * equation->thermalConductivityWattsPerMeterKelvin;
                    weightedAlbedo += entry.thicknessMeters * equation->surfaceBondAlbedo;
                    weightedMatteRgb += static_cast<float>(entry.thicknessMeters) *
                                        glm::vec3{static_cast<float>(equation->matteAlbedoRed),
                                                  static_cast<float>(equation->matteAlbedoGreen),
                                                  static_cast<float>(equation->matteAlbedoBlue)};
                }
            }
            if (thicknessSum > 0.0) {
                interpolatedInOut.ironFraction = std::clamp(ironThickness / thicknessSum, 0.0, 1.0);
                interpolatedInOut.mixture.thermalConductivityWattsPerMeterKelvin = weightedConductivity / thicknessSum;
                interpolatedInOut.mixture.surfaceAlbedo = std::clamp(weightedAlbedo / thicknessSum, 0.0, 1.0);
                interpolatedInOut.matteAlbedoRgb = weightedMatteRgb / static_cast<float>(thicknessSum);
            }
        }
    }
}

} // namespace

AuthoritativeFlowColumnData interpolateAuthoritativeFlowColumnData(
    const std::array<const AuthoritativeFlowColumnData*, 3>& vertices,
    const std::array<double, 3>& barycentricWeights) noexcept {
    AuthoritativeFlowColumnData result{};
    double density = 0.0;
    double specificHeatCapacity = 0.0;
    double latentHeatOfFusion = 0.0;
    double firstMeltSolidus = 0.0;
    double massWeightedSolidus = 0.0;
    double liquidus = 0.0;
    double meltPercolationThreshold = 0.0;
    double thermalConductivity = 0.0;
    double surfaceEmissivity = 0.0;
    double surfaceAlbedo = 0.0;
    double weightedLogLiquidViscosity = 0.0;
    double weightedLogSolidViscosity = 0.0;
    glm::vec3 interpolatedMatteAlbedoRgb{0.0f, 0.0f, 0.0f};

    for (std::size_t index = 0U; index < 3U; ++index) {
        const auto& vertex = *vertices[index];
        const double weight = barycentricWeights[index];
        result.elevationMeters += weight * vertex.elevationMeters;
        result.temperatureKelvin += weight * vertex.temperatureKelvin;
        result.surfaceSkinTemperatureKelvin += weight * vertex.surfaceSkinTemperatureKelvin;
        result.pressurePascals += weight * vertex.pressurePascals;
        result.ironFraction += weight * vertex.ironFraction;
        result.liquidMassFraction += weight * vertex.liquidMassFraction;
        result.availableLiquidDepthMeters += weight * vertex.availableLiquidDepthMeters;
        result.shellThicknessMeters += weight * vertex.shellThicknessMeters;
        result.gravityMetersPerSecondSquared += weight * vertex.gravityMetersPerSecondSquared;
        result.substrateTemperatureKelvin += weight * vertex.substrateTemperatureKelvin;
        result.substrateConductanceWattsPerSquareMeterKelvin +=
            weight * vertex.substrateConductanceWattsPerSquareMeterKelvin;
        result.thermalExpansivityPerKelvin += weight * vertex.thermalExpansivityPerKelvin;
        result.globalTangentVelocityMetersPerSecond += weight * vertex.globalTangentVelocityMetersPerSecond;
        interpolatedMatteAlbedoRgb += static_cast<float>(weight) * vertex.matteAlbedoRgb;

        density += weight * vertex.mixture.densityKilogramsPerCubicMeter;
        specificHeatCapacity += weight * vertex.mixture.specificHeatCapacityJoulesPerKilogramKelvin;
        latentHeatOfFusion += weight * vertex.mixture.latentHeatOfFusionJoulesPerKilogram;
        firstMeltSolidus += weight * vertex.mixture.firstMeltSolidusTemperatureKelvin;
        massWeightedSolidus += weight * vertex.mixture.massWeightedSolidusTemperatureKelvin;
        liquidus += weight * vertex.mixture.liquidusTemperatureKelvin;
        meltPercolationThreshold += weight * vertex.mixture.meltPercolationThreshold;
        thermalConductivity += weight * vertex.mixture.thermalConductivityWattsPerMeterKelvin;
        surfaceEmissivity += weight * vertex.mixture.surfaceEmissivity;
        surfaceAlbedo += weight * vertex.mixture.surfaceAlbedo;
        weightedLogLiquidViscosity += weight * std::log(std::max(vertex.mixture.liquidViscosityPascalSeconds, 1.0e-12));
        weightedLogSolidViscosity +=
            weight * std::log(std::max(vertex.mixture.solidReferenceViscosityPascalSeconds, 1.0e-12));
    }

    // Preserve exact constant reproduction when all three Delaunay vertices share identical values
    // (eliminating ~1e-16 barycentric weight sum roundoff on uniform-state controls).
    const auto preserveConstant = [&](double& target, double first, double second, double third) noexcept {
        if (first == second && second == third) {
            target = first;
        }
    };
    preserveConstant(result.elevationMeters, vertices[0]->elevationMeters, vertices[1]->elevationMeters,
                     vertices[2]->elevationMeters);
    preserveConstant(result.temperatureKelvin, vertices[0]->temperatureKelvin, vertices[1]->temperatureKelvin,
                     vertices[2]->temperatureKelvin);
    preserveConstant(result.surfaceSkinTemperatureKelvin, vertices[0]->surfaceSkinTemperatureKelvin,
                     vertices[1]->surfaceSkinTemperatureKelvin, vertices[2]->surfaceSkinTemperatureKelvin);
    preserveConstant(result.gravityMetersPerSecondSquared, vertices[0]->gravityMetersPerSecondSquared,
                     vertices[1]->gravityMetersPerSecondSquared, vertices[2]->gravityMetersPerSecondSquared);
    preserveConstant(result.thermalExpansivityPerKelvin, vertices[0]->thermalExpansivityPerKelvin,
                     vertices[1]->thermalExpansivityPerKelvin, vertices[2]->thermalExpansivityPerKelvin);
    preserveConstant(density, vertices[0]->mixture.densityKilogramsPerCubicMeter,
                     vertices[1]->mixture.densityKilogramsPerCubicMeter,
                     vertices[2]->mixture.densityKilogramsPerCubicMeter);
    preserveConstant(specificHeatCapacity, vertices[0]->mixture.specificHeatCapacityJoulesPerKilogramKelvin,
                     vertices[1]->mixture.specificHeatCapacityJoulesPerKilogramKelvin,
                     vertices[2]->mixture.specificHeatCapacityJoulesPerKilogramKelvin);
    preserveConstant(latentHeatOfFusion, vertices[0]->mixture.latentHeatOfFusionJoulesPerKilogram,
                     vertices[1]->mixture.latentHeatOfFusionJoulesPerKilogram,
                     vertices[2]->mixture.latentHeatOfFusionJoulesPerKilogram);
    preserveConstant(firstMeltSolidus, vertices[0]->mixture.firstMeltSolidusTemperatureKelvin,
                     vertices[1]->mixture.firstMeltSolidusTemperatureKelvin,
                     vertices[2]->mixture.firstMeltSolidusTemperatureKelvin);
    preserveConstant(massWeightedSolidus, vertices[0]->mixture.massWeightedSolidusTemperatureKelvin,
                     vertices[1]->mixture.massWeightedSolidusTemperatureKelvin,
                     vertices[2]->mixture.massWeightedSolidusTemperatureKelvin);
    preserveConstant(liquidus, vertices[0]->mixture.liquidusTemperatureKelvin,
                     vertices[1]->mixture.liquidusTemperatureKelvin, vertices[2]->mixture.liquidusTemperatureKelvin);
    preserveConstant(meltPercolationThreshold, vertices[0]->mixture.meltPercolationThreshold,
                     vertices[1]->mixture.meltPercolationThreshold, vertices[2]->mixture.meltPercolationThreshold);
    preserveConstant(thermalConductivity, vertices[0]->mixture.thermalConductivityWattsPerMeterKelvin,
                     vertices[1]->mixture.thermalConductivityWattsPerMeterKelvin,
                     vertices[2]->mixture.thermalConductivityWattsPerMeterKelvin);
    preserveConstant(surfaceEmissivity, vertices[0]->mixture.surfaceEmissivity, vertices[1]->mixture.surfaceEmissivity,
                     vertices[2]->mixture.surfaceEmissivity);
    preserveConstant(surfaceAlbedo, vertices[0]->mixture.surfaceAlbedo, vertices[1]->mixture.surfaceAlbedo,
                     vertices[2]->mixture.surfaceAlbedo);

    result.mixture.densityKilogramsPerCubicMeter = density;
    result.mixture.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacity;
    result.mixture.latentHeatOfFusionJoulesPerKilogram = latentHeatOfFusion;
    result.mixture.firstMeltSolidusTemperatureKelvin = firstMeltSolidus;
    result.mixture.massWeightedSolidusTemperatureKelvin = massWeightedSolidus;
    result.mixture.liquidusTemperatureKelvin = liquidus;
    result.mixture.meltPercolationThreshold = meltPercolationThreshold;
    result.mixture.thermalConductivityWattsPerMeterKelvin = thermalConductivity;
    result.mixture.surfaceEmissivity = surfaceEmissivity;
    result.mixture.surfaceAlbedo = surfaceAlbedo;
    result.mixture.liquidViscosityPascalSeconds = std::exp(weightedLogLiquidViscosity);
    result.mixture.solidReferenceViscosityPascalSeconds = std::exp(weightedLogSolidViscosity);
    preserveConstant(result.mixture.liquidViscosityPascalSeconds, vertices[0]->mixture.liquidViscosityPascalSeconds,
                     vertices[1]->mixture.liquidViscosityPascalSeconds,
                     vertices[2]->mixture.liquidViscosityPascalSeconds);
    preserveConstant(result.mixture.solidReferenceViscosityPascalSeconds,
                     vertices[0]->mixture.solidReferenceViscosityPascalSeconds,
                     vertices[1]->mixture.solidReferenceViscosityPascalSeconds,
                     vertices[2]->mixture.solidReferenceViscosityPascalSeconds);
    result.matteAlbedoRgb = (vertices[0]->matteAlbedoRgb == vertices[1]->matteAlbedoRgb &&
                             vertices[1]->matteAlbedoRgb == vertices[2]->matteAlbedoRgb)
                                ? vertices[0]->matteAlbedoRgb
                                : interpolatedMatteAlbedoRgb;
    result.valid = true;
    return result;
}

AuthoritativeFlowColumnData sampleAuthoritativeFlowColumnAtDirection(
    const planetRun::Snapshot& planetSnapshot, glm::dvec3 unitDirection, std::uint32_t& triangleHintInOut,
    std::map<std::uint32_t, AuthoritativeFlowColumnData>& columnCache) {
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->grid) {
        return {};
    }
    const auto& grid = *planetSnapshot.sample->matter->grid;
    const core::Vector3Double sphereDirection{unitDirection.x, unitDirection.y, unitDirection.z};
    const auto location =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, sphereDirection, triangleHintInOut);

    std::array<const AuthoritativeFlowColumnData*, 3> vertexColumns{};
    for (std::size_t vertexIndex = 0U; vertexIndex < 3U; ++vertexIndex) {
        const std::uint32_t columnIndex = location.vertexCellIndices[vertexIndex];
        auto iterator = columnCache.find(columnIndex);
        if (iterator == columnCache.end()) {
            iterator =
                columnCache.emplace(columnIndex, readAuthoritativeFlowColumnData(planetSnapshot, columnIndex)).first;
        }
        if (!iterator->second.valid) {
            return {};
        }
        vertexColumns[vertexIndex] = &iterator->second;
    }
    return interpolateAuthoritativeFlowColumnData(vertexColumns, location.barycentricWeights);
}

InitialMobileLayerSample evaluateInitialMobileLayerSample(const AuthoritativeFlowColumnData& interpolated) noexcept {
    const double cellTemperature = std::max(1.0, interpolated.temperatureKelvin);
    const double localLiquidFraction =
        interpolated.availableLiquidDepthMeters > 0.0
            ? simulation::surfaceFlow::evaluateCellLiquidFraction(
                  cellTemperature, interpolated.mixture.firstMeltSolidusTemperatureKelvin,
                  interpolated.mixture.liquidusTemperatureKelvin)
            : 0.0;
    const double percolationThreshold = std::clamp(interpolated.mixture.meltPercolationThreshold, 0.0, 0.999);
    const double mobileMeltFraction =
        localLiquidFraction > percolationThreshold
            ? std::clamp((localLiquidFraction - percolationThreshold) / (1.0 - percolationThreshold), 0.0, 1.0)
            : 0.0;
    double mobileDepth = 0.0;
    if (interpolated.hasAuthoritativePendingSurfaceFluid) {
        // Authoritative erupted/impact surface fluid preserves its true depth directly (bounded by free-surface cap)
        // whenever above percolation lockup, never clipped by the coarse mantle shell linear heuristic.
        mobileDepth =
            localLiquidFraction > percolationThreshold
                ? std::min(interpolated.availableLiquidDepthMeters, defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters)
                : 0.0;
    } else {
        const double activeLayerThickness =
            std::min(interpolated.shellThicknessMeters, defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters);
        mobileDepth = std::min(interpolated.availableLiquidDepthMeters, mobileMeltFraction * activeLayerThickness);
    }
    if (!(mobileDepth > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        mobileDepth = 0.0;
    }
    return InitialMobileLayerSample{
        .temperatureKelvin = cellTemperature,
        .liquidMassFraction = localLiquidFraction,
        .mobileDepthMeters = mobileDepth,
    };
}

void applyAuthoritativeElevationAndCascadeMeltToFlowColumn(
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler& authoritativeElevation, glm::dvec3 unitDirection,
    std::uint32_t& authoritativeElevationHintInOut, AuthoritativeFlowColumnData& interpolatedInOut,
    const planetRun::Snapshot* planetSnapshot) noexcept {
    double authoritativeSkinKelvin = 0.0;
    glm::vec3 authoritativeAlbedoRgb = interpolatedInOut.matteAlbedoRgb;
    surfaceExplorer::UnifiedAuthoritativeElevationSampler::CascadeMoltenFluidSample cascadeMelt{};
    if (authoritativeElevation.active) {
        interpolatedInOut.elevationMeters = authoritativeElevation.sampleElevationMeters(
            unitDirection, authoritativeElevationHintInOut, &authoritativeSkinKelvin, &authoritativeAlbedoRgb,
            &cascadeMelt);
        if (std::isfinite(authoritativeSkinKelvin) && authoritativeSkinKelvin > 0.0) {
            interpolatedInOut.surfaceSkinTemperatureKelvin = authoritativeSkinKelvin;
        }
        interpolatedInOut.matteAlbedoRgb = authoritativeAlbedoRgb;
    }

    // Resolve any authoritative CrustalSurfaceState::pendingMobileSurfaceFluid cell at unitDirection so erupted lava
    // and impact melt carry their true surface temperature and EOS properties (never deep L=5 mantle overrides).
    const simulation::crustalSurface::CrustalSurfaceState* crustal =
        authoritativeElevation.crustalSurface != nullptr
            ? authoritativeElevation.crustalSurface
            : (planetSnapshot != nullptr ? planetSnapshot->crustalSurface.get() : nullptr);
    const simulation::crustalSurface::PendingMobileSurfaceFluidCell* pendingCell = nullptr;
    std::size_t pendingSlotIndex = 0U;
    if (crustal != nullptr && !crustal->pendingMobileSurfaceFluid.cells.empty()) {
        std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> fallbackGrid;
        const world::voronoiSphere::VoronoiSphereGrid* surfaceGrid = authoritativeElevation.surfaceGrid.get();
        if (surfaceGrid == nullptr && crustal->cellCount > 0U) {
            if (const auto hierarchy =
                    simulation::sphericalMultigrid::acquireSphericalGridHierarchy(crustal->subdivisionLevel);
                hierarchy && !hierarchy->gridsByLevel.empty() &&
                hierarchy->gridsByLevel.back()->totalCellCount == crustal->cellCount) {
                fallbackGrid = hierarchy->gridsByLevel.back();
                surfaceGrid = fallbackGrid.get();
            }
        }
        if (surfaceGrid != nullptr) {
            std::uint32_t pendingHint = authoritativeElevationHintInOut;
            const core::Vector3Double directionCore{unitDirection.x, unitDirection.y, unitDirection.z};
            const auto location =
                world::voronoiSphere::locateDelaunayBarycentricWithHint(*surfaceGrid, directionCore, pendingHint);
            pendingCell = findPendingSurfaceFluidCell(crustal->pendingMobileSurfaceFluid, location.nearestCellIndex,
                                                      pendingSlotIndex);
        }
    }

    if (interpolatedInOut.availableLiquidDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
        return;
    }

    const bool hasCascadeFluid =
        authoritativeElevation.active && std::isfinite(cascadeMelt.mobileDepthMeters) &&
        cascadeMelt.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters &&
        std::isfinite(authoritativeSkinKelvin) && authoritativeSkinKelvin >= cascadeMelt.solidusTemperatureKelvin &&
        cascadeMelt.liquidusTemperatureKelvin > cascadeMelt.solidusTemperatureKelvin;
    if (hasCascadeFluid) {
        interpolatedInOut.availableLiquidDepthMeters = cascadeMelt.mobileDepthMeters;
        // Use true surface fluid temperature (never std::max(deepMantleTemperature, authoritativeSkinKelvin)).
        interpolatedInOut.temperatureKelvin = authoritativeSkinKelvin;
        interpolatedInOut.mixture.firstMeltSolidusTemperatureKelvin = cascadeMelt.solidusTemperatureKelvin;
        interpolatedInOut.mixture.massWeightedSolidusTemperatureKelvin = cascadeMelt.solidusTemperatureKelvin;
        interpolatedInOut.mixture.liquidusTemperatureKelvin = cascadeMelt.liquidusTemperatureKelvin;
        if (pendingCell != nullptr &&
            pendingCell->thicknessMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
            applyPendingSurfaceFluidEosProperties(crustal->pendingMobileSurfaceFluid, pendingSlotIndex, *pendingCell,
                                                  interpolatedInOut);
            interpolatedInOut.hasAuthoritativePendingSurfaceFluid = true;
        }
        return;
    }

    // When the regional cascade is inactive/uniform or did not carve a sub-cell shoreline inside this cell, bind
    // directly to authoritative pendingMobileSurfaceFluid at its true surface temperature and EOS properties.
    const bool cascadeOwnsSubCellShoreline = authoritativeElevation.active &&
                                             !authoritativeElevation.isUniformElevation &&
                                             authoritativeElevation.hasAnyPotentialCascadeMobileFluid &&
                                             authoritativeElevation.regionalCascadeCache != nullptr;
    if (!cascadeOwnsSubCellShoreline && pendingCell != nullptr && std::isfinite(pendingCell->thicknessMeters) &&
        pendingCell->thicknessMeters > simulation::surfaceFlow::defaultWettingThresholdMeters &&
        std::isfinite(pendingCell->temperatureKelvin) && pendingCell->solidusTemperatureKelvin > 0.0 &&
        pendingCell->liquidusTemperatureKelvin > pendingCell->solidusTemperatureKelvin &&
        pendingCell->temperatureKelvin > pendingCell->solidusTemperatureKelvin) {
        interpolatedInOut.availableLiquidDepthMeters = pendingCell->thicknessMeters;
        interpolatedInOut.temperatureKelvin = pendingCell->temperatureKelvin;
        interpolatedInOut.surfaceSkinTemperatureKelvin = pendingCell->temperatureKelvin;
        interpolatedInOut.hasAuthoritativePendingSurfaceFluid = true;
        applyPendingSurfaceFluidEosProperties(crustal->pendingMobileSurfaceFluid, pendingSlotIndex, *pendingCell,
                                              interpolatedInOut);
        interpolatedInOut.substrateTemperatureKelvin =
            std::min(interpolatedInOut.substrateTemperatureKelvin, pendingCell->temperatureKelvin);
    }
}

simulation::surfaceFlow::SurfaceFlowCellState buildInitialSurfaceFlowCellState(
    const AuthoritativeFlowColumnData& interpolated, double bedElevationMeters, double mobileDepthMeters,
    double cellTemperatureKelvin, double localLiquidFraction, double boundaryRelaxationPerSecond) noexcept {
    const auto& mixture = interpolated.mixture;
    return simulation::surfaceFlow::SurfaceFlowCellState{
        .bedElevationMeters = bedElevationMeters,
        .mobileDepthMeters = mobileDepthMeters,
        .accretedBedThicknessMeters = 0.0,
        .temperatureKelvin = cellTemperatureKelvin,
        .densityKilogramsPerCubicMeter = mixture.densityKilogramsPerCubicMeter,
        .liquidMassFraction = localLiquidFraction,
        .specificHeatCapacityJoulesPerKilogramKelvin = mixture.specificHeatCapacityJoulesPerKilogramKelvin,
        .latentHeatOfFusionJoulesPerKilogram = mixture.latentHeatOfFusionJoulesPerKilogram,
        .solidusTemperatureKelvin = mixture.firstMeltSolidusTemperatureKelvin,
        .liquidusTemperatureKelvin = mixture.liquidusTemperatureKelvin,
        .liquidViscosityPascalSeconds = mixture.liquidViscosityPascalSeconds,
        .solidReferenceViscosityPascalSeconds = mixture.solidReferenceViscosityPascalSeconds,
        .meltPercolationThreshold = mixture.meltPercolationThreshold,
        .thermalConductivityWattsPerMeterKelvin = mixture.thermalConductivityWattsPerMeterKelvin,
        .surfaceEmissivity = mixture.surfaceEmissivity,
        .surfaceAlbedo = mixture.surfaceAlbedo,
        .gravityMetersPerSecondSquared = interpolated.gravityMetersPerSecondSquared,
        .substrateTemperatureKelvin = interpolated.substrateTemperatureKelvin,
        .substrateConductanceWattsPerSquareMeterKelvin = interpolated.substrateConductanceWattsPerSquareMeterKelvin,
        .boundaryPrescribedHeadMeters = interpolated.elevationMeters,
        .boundaryRelaxationRatePerSecond = boundaryRelaxationPerSecond,
        .boundaryTemperatureKelvin = cellTemperatureKelvin,
    };
}

} // namespace derivean::engine::surfaceFlowPatch
