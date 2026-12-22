// Cohesive authoritative flow column interpolator & pending-fluid EOS binder (257 lines).
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/common.hpp>

namespace derivean::engine::surfaceFlowPatch {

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
    double greenhouseBlanketingFactor = 0.0;
    glm::vec3 interpolatedMatteAlbedoRgb{0.0f, 0.0f, 0.0f};

    for (std::size_t index = 0U; index < 3U; ++index) {
        const auto& vertex = *vertices[index];
        const double weight = barycentricWeights[index];
        result.elevationMeters += weight * vertex.elevationMeters;
        result.temperatureKelvin += weight * vertex.temperatureKelvin;
        result.surfaceSkinTemperatureKelvin += weight * vertex.surfaceSkinTemperatureKelvin;
        result.pressurePascals += weight * vertex.pressurePascals;
        greenhouseBlanketingFactor += weight * vertex.greenhouseBlanketingFactor;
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
    preserveConstant(result.pressurePascals, vertices[0]->pressurePascals, vertices[1]->pressurePascals,
                     vertices[2]->pressurePascals);
    preserveConstant(greenhouseBlanketingFactor, vertices[0]->greenhouseBlanketingFactor,
                     vertices[1]->greenhouseBlanketingFactor, vertices[2]->greenhouseBlanketingFactor);
    result.greenhouseBlanketingFactor =
        std::isfinite(greenhouseBlanketingFactor) ? std::max(greenhouseBlanketingFactor, 1.0) : 1.0;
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
    const auto* grid = planetSnapshot.surfaceGrid();
    if (grid == nullptr) {
        return {};
    }
    const core::Vector3Double sphereDirection{unitDirection.x, unitDirection.y, unitDirection.z};
    const auto location =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(*grid, sphereDirection, triangleHintInOut);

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
    const planetRun::Snapshot* /*planetSnapshot*/) noexcept {
    double authoritativeSkinKelvin = 0.0;
    glm::vec3 authoritativeAlbedoRgb = interpolatedInOut.matteAlbedoRgb;
    if (authoritativeElevation.active) {
        interpolatedInOut.elevationMeters = authoritativeElevation.sampleElevationMeters(
            unitDirection, authoritativeElevationHintInOut, &authoritativeSkinKelvin, &authoritativeAlbedoRgb);
        if (std::isfinite(authoritativeSkinKelvin) && authoritativeSkinKelvin > 0.0) {
            interpolatedInOut.surfaceSkinTemperatureKelvin = authoritativeSkinKelvin;
        }
        interpolatedInOut.matteAlbedoRgb = authoritativeAlbedoRgb;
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
