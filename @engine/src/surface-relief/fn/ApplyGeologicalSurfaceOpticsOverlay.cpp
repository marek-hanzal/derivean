#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <algorithm>
#include <cstddef>
#include <glm/common.hpp>

namespace derivean::engine::surfaceExplorer {

void applyGeologicalSurfaceOpticsOverlay(
    const SurfaceProcessReliefFields& processFields, std::span<const float> cellPlasticDamages,
    std::span<const float> cellLiquidMassFractions, const SurfaceHydrosphereReliefFields* hydrosphere,
    bool hasAuthoritativeSurfaceWater, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights, glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
    std::uint64_t planetSeed, double localElevationMeters, double macroBaseElevationMeters,
    double surfaceTemperatureKelvin, double filterWidthMeters, glm::vec3& matteAlbedoRgbInOut,
    SurfaceOpticalProperties* opticalPropertiesInOut, const SurfaceProcessPointSample* preInterpolatedProcess,
    double localSlopeMagnitudeOverride) noexcept {
    const std::size_t cellCount = processFields.columnCount();
    if (!processFields.valid || cellCount == 0U || vertexCellIndices[0U] >= cellCount ||
        vertexCellIndices[1U] >= cellCount || vertexCellIndices[2U] >= cellCount) {
        return;
    }

    double liquidMassFraction = 0.0;
    if (cellLiquidMassFractions.size() == cellCount) {
        liquidMassFraction = std::clamp(
            barycentricWeights[0U] * static_cast<double>(cellLiquidMassFractions[vertexCellIndices[0U]]) +
                barycentricWeights[1U] * static_cast<double>(cellLiquidMassFractions[vertexCellIndices[1U]]) +
                barycentricWeights[2U] * static_cast<double>(cellLiquidMassFractions[vertexCellIndices[2U]]),
            0.0, 1.0);
    }
    if (surfaceTemperatureKelvin > geologicalOpticsHotGuardUpperKelvin ||
        liquidMassFraction > geologicalOpticsLiquidGuardUpperFraction) {
        return;
    }

    bool hasNearbyWetBasin = false;
    bool isSubmerged = false;
    double heightAboveWaterlineMeters = 1.0e6;
    double wetDomainWeight = 0.0;
    if (hasAuthoritativeSurfaceWater && hydrosphere != nullptr &&
        hydrosphere->cellWaterDepthMeters.size() == cellCount &&
        hydrosphere->cellWaterSurfaceElevationMeters.size() == cellCount) {
        const detail::ResolvedHydrosphereWetBasin wetBasin =
            detail::resolveHydrosphereWetBasin(*hydrosphere, vertexCellIndices, barycentricWeights, false);
        if (wetBasin.valid) {
            hasNearbyWetBasin = true;
            wetDomainWeight = wetBasin.wetDomainWeight;
            const double rawWaterDepthMeters = wetBasin.localWaterSurfaceElevationMeters - localElevationMeters;
            if (rawWaterDepthMeters > 0.0) {
                isSubmerged = true;
                heightAboveWaterlineMeters = -(rawWaterDepthMeters * wetBasin.wetDomainWeight);
            } else {
                heightAboveWaterlineMeters = -rawWaterDepthMeters;
            }
        }
    }

    const SurfaceProcessPointSample processSample =
        preInterpolatedProcess != nullptr
            ? *preInterpolatedProcess
            : interpolateSurfaceProcessPoint(processFields, cellPlasticDamages, vertexCellIndices, barycentricWeights);
    const GeologicalSurfaceOpticsSample evaluated = evaluateGeologicalSurfaceOptics(GeologicalSurfaceOpticsQuery{
        .surfaceDirectionUnit = surfaceDirectionUnit,
        .planetRadiusMeters = planetRadiusMeters,
        .planetSeed = planetSeed,
        .localElevationMeters = localElevationMeters,
        .macroBaseElevationMeters = macroBaseElevationMeters,
        .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .filterWidthMeters = filterWidthMeters,
        .localSlopeMagnitudeOverride = localSlopeMagnitudeOverride,
        .hasAtmosphere = processFields.hasAtmosphere,
        .hasSurfaceHydrosphere = processFields.hasSurfaceHydrosphere,
        .environmentalLapseRateKelvinPerMeter = processFields.environmentalLapseRateKelvinPerMeter,
        .hasNearbyWetBasin = hasNearbyWetBasin,
        .isSubmerged = isSubmerged,
        .heightAboveWaterlineMeters = heightAboveWaterlineMeters,
        .wetDomainWeight = wetDomainWeight,
        .process = processSample,
    });
    if (!evaluated.applied) {
        return;
    }
    matteAlbedoRgbInOut = glm::mix(matteAlbedoRgbInOut, evaluated.matteAlbedoRgb, evaluated.blendWeight);
    if (opticalPropertiesInOut != nullptr) {
        *opticalPropertiesInOut =
            blendSurfaceOpticalProperties(*opticalPropertiesInOut, evaluated.opticalProperties, evaluated.blendWeight);
    }
}

} // namespace derivean::engine::surfaceExplorer
