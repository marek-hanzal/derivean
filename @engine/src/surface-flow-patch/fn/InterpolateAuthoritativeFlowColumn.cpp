#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"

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
