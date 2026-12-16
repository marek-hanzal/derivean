#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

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

    for (std::size_t index = 0U; index < 3U; ++index) {
        const auto& vertex = *vertices[index];
        const double weight = barycentricWeights[index];
        result.elevationMeters += weight * vertex.elevationMeters;
        result.temperatureKelvin += weight * vertex.temperatureKelvin;
        result.pressurePascals += weight * vertex.pressurePascals;
        result.ironFraction += weight * vertex.ironFraction;
        result.liquidMassFraction += weight * vertex.liquidMassFraction;
        result.availableLiquidDepthMeters += weight * vertex.availableLiquidDepthMeters;
        result.shellThicknessMeters += weight * vertex.shellThicknessMeters;
        result.gravityMetersPerSecondSquared += weight * vertex.gravityMetersPerSecondSquared;
        result.substrateTemperatureKelvin += weight * vertex.substrateTemperatureKelvin;
        result.substrateConductanceWattsPerSquareMeterKelvin +=
            weight * vertex.substrateConductanceWattsPerSquareMeterKelvin;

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
    const double activeLayerThickness =
        std::min(interpolated.shellThicknessMeters, defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters);
    double mobileDepth = std::min(interpolated.availableLiquidDepthMeters, localLiquidFraction * activeLayerThickness);
    if (!(mobileDepth > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        mobileDepth = 0.0;
    }
    return InitialMobileLayerSample{
        .temperatureKelvin = cellTemperature,
        .liquidMassFraction = localLiquidFraction,
        .mobileDepthMeters = mobileDepth,
    };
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
