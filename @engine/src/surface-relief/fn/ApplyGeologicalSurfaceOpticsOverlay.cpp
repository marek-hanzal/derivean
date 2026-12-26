#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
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
    double localSlopeMagnitudeOverride, const MultiscaleLandformEvaluation* landformEvaluation,
    SurfaceMaterialLayerStack* layerStackOut) noexcept {
    const std::size_t cellCount = processFields.columnCount();
    if (!processFields.valid || cellCount == 0U || vertexCellIndices[0U] >= cellCount ||
        vertexCellIndices[1U] >= cellCount || vertexCellIndices[2U] >= cellCount) {
        return;
    }

    const SurfaceProcessPointSample processSample =
        preInterpolatedProcess != nullptr
            ? *preInterpolatedProcess
            : interpolateSurfaceProcessPoint(processFields, cellPlasticDamages, vertexCellIndices, barycentricWeights,
                                             false);
    const auto& basaltEquation = simulation::thermodynamics::basaltEquationOfState;
    const auto& felsicEquation = simulation::thermodynamics::felsicEquationOfState;
    const glm::vec3 basaltAlbedo{static_cast<float>(basaltEquation.matteAlbedoRed),
                                 static_cast<float>(basaltEquation.matteAlbedoGreen),
                                 static_cast<float>(basaltEquation.matteAlbedoBlue)};
    const glm::vec3 felsicAlbedo{static_cast<float>(felsicEquation.matteAlbedoRed),
                                 static_cast<float>(felsicEquation.matteAlbedoGreen),
                                 static_cast<float>(felsicEquation.matteAlbedoBlue)};
    const glm::vec3 rawCrustalAlbedo = computeCrustalMatteSurfaceAlbedoRgb(
        basaltAlbedo, felsicAlbedo, static_cast<double>(processSample.felsicSilicateFraction),
        static_cast<double>(processSample.surfaceIronMassFraction));

    double liquidMassFraction = 0.0;
    if (cellLiquidMassFractions.size() == cellCount) {
        liquidMassFraction = std::clamp(
            barycentricWeights[0U] * static_cast<double>(cellLiquidMassFractions[vertexCellIndices[0U]]) +
                barycentricWeights[1U] * static_cast<double>(cellLiquidMassFractions[vertexCellIndices[1U]]) +
                barycentricWeights[2U] * static_cast<double>(cellLiquidMassFractions[vertexCellIndices[2U]]),
            0.0, 1.0);
    }
    const SurfaceOpticalProperties baseOpticalProperties =
        sanitizeSurfaceOpticalProperties(SurfaceOpticalProperties{}, static_cast<float>(surfaceTemperatureKelvin));
    const std::uint8_t rawLithologyFamily = processSample.felsicSilicateFraction >= 0.40f
                                                ? surfaceLithologyFamilyGraniteFelsic
                                                : surfaceLithologyFamilyBasaltMafic;
    if (surfaceTemperatureKelvin > geologicalOpticsHotGuardUpperKelvin ||
        liquidMassFraction > geologicalOpticsLiquidGuardUpperFraction) {
        matteAlbedoRgbInOut = rawCrustalAlbedo;
        if (opticalPropertiesInOut != nullptr) {
            *opticalPropertiesInOut = baseOpticalProperties;
        }
        if (layerStackOut != nullptr) {
            *layerStackOut = sanitizeSurfaceMaterialLayerStack(SurfaceMaterialLayerStack{
                .mineralSubstrateAlbedoRgb = rawCrustalAlbedo,
                .lithologyFamily = rawLithologyFamily,
            });
        }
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

    const double resolvedSeaLevelElevationMeters =
        std::isfinite(processFields.referenceBaseElevationMeters) ? processFields.referenceBaseElevationMeters : 0.0;
    const double resolvedLapseBaseElevationMeters =
        std::isfinite(macroBaseElevationMeters)
            ? macroBaseElevationMeters
            : (std::isfinite(processFields.referenceBaseElevationMeters) ? processFields.referenceBaseElevationMeters
                                                                         : localElevationMeters);
    const GeologicalSurfaceOpticsSample evaluated = evaluateGeologicalSurfaceOptics(GeologicalSurfaceOpticsQuery{
        .surfaceDirectionUnit = surfaceDirectionUnit,
        .planetRadiusMeters = planetRadiusMeters,
        .planetSeed = planetSeed,
        .localElevationMeters = localElevationMeters,
        .macroBaseElevationMeters = resolvedLapseBaseElevationMeters,
        .seaLevelElevationMeters = resolvedSeaLevelElevationMeters,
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
        .landform = landformEvaluation != nullptr ? *landformEvaluation : MultiscaleLandformEvaluation{},
    });
    if (!evaluated.applied) {
        matteAlbedoRgbInOut = rawCrustalAlbedo;
        if (opticalPropertiesInOut != nullptr) {
            *opticalPropertiesInOut = baseOpticalProperties;
        }
        if (layerStackOut != nullptr) {
            *layerStackOut = sanitizeSurfaceMaterialLayerStack(SurfaceMaterialLayerStack{
                .mineralSubstrateAlbedoRgb = rawCrustalAlbedo,
                .lithologyFamily = rawLithologyFamily,
            });
        }
        return;
    }
    matteAlbedoRgbInOut = glm::mix(rawCrustalAlbedo, evaluated.matteAlbedoRgb, evaluated.blendWeight);
    if (opticalPropertiesInOut != nullptr) {
        *opticalPropertiesInOut =
            blendSurfaceOpticalProperties(baseOpticalProperties, evaluated.opticalProperties, evaluated.blendWeight);
    }
    if (layerStackOut != nullptr) {
        *layerStackOut = blendSurfaceMaterialLayerStackWithRawCrust(rawCrustalAlbedo, rawLithologyFamily,
                                                                    evaluated.layerStack, evaluated.blendWeight);
    }
}

} // namespace derivean::engine::surfaceExplorer
