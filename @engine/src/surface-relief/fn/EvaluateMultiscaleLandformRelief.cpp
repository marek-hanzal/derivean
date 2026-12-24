#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"

#include "surface-relief/fn/EvaluateCoastalAndAeolianRelief.hpp"
#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"
#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "surface-relief/fn/InterpolateOceanWindWaveDecomposition.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

MultiscaleLandformEvaluation applyMultiscaleLandformRelief(const MultiscaleLandformReliefInputs& inputs,
                                                           double& elevationMetersInOut,
                                                           SurfaceProcessPointSample* resolvedProcessSampleOut,
                                                           bool* resolvedProcessSampleValidOut) noexcept {
    if (resolvedProcessSampleValidOut != nullptr) {
        *resolvedProcessSampleValidOut = false;
    }
    if (inputs.processFields == nullptr || !inputs.processFields->valid) {
        return {};
    }
    const std::size_t cellCount = inputs.processFields->columnCount();
    if (cellCount == 0U || inputs.vertexCellIndices[0U] >= cellCount || inputs.vertexCellIndices[1U] >= cellCount ||
        inputs.vertexCellIndices[2U] >= cellCount || !std::isfinite(elevationMetersInOut) ||
        !std::isfinite(inputs.surfaceTemperatureKelvin)) {
        return {};
    }

    // Ultra-fast early-out guards (< 15 ns): molten silicate crust and deep abyssal ocean (> 510 m below waterline).
    constexpr double moltenLandformTemperatureLimitKelvin = 1'100.0;
    constexpr double moltenLandformLiquidFractionLimit = 0.05;
    if (inputs.surfaceTemperatureKelvin >= moltenLandformTemperatureLimitKelvin ||
        isDeepSubmergedAbyssalHydrosphereBed(inputs.hydrosphere, inputs.hasAuthoritativeSurfaceWater,
                                             inputs.vertexCellIndices, inputs.barycentricWeights,
                                             elevationMetersInOut)) {
        return {};
    }

    double liquidMassFraction = 0.0;
    if (inputs.cellLiquidMassFractions.size() == cellCount) {
        liquidMassFraction =
            std::clamp(inputs.barycentricWeights[0U] *
                               static_cast<double>(inputs.cellLiquidMassFractions[inputs.vertexCellIndices[0U]]) +
                           inputs.barycentricWeights[1U] *
                               static_cast<double>(inputs.cellLiquidMassFractions[inputs.vertexCellIndices[1U]]) +
                           inputs.barycentricWeights[2U] *
                               static_cast<double>(inputs.cellLiquidMassFractions[inputs.vertexCellIndices[2U]]),
                       0.0, 1.0);
        if (liquidMassFraction >= moltenLandformLiquidFractionLimit) {
            return {};
        }
    }

    // Resolve continuous interpolated process fields ONCE (bit-exact across SingleDelaunayTriangleRegion and general
    // Delaunay paths) and export for reuse by applyGeologicalSurfaceOpticsOverlay.
    const SurfaceProcessPointSample processSample =
        inputs.cachedProcessCorners != nullptr
            ? interpolateSurfaceProcessCornerSamples(*inputs.cachedProcessCorners, inputs.barycentricWeights, true)
            : interpolateSurfaceProcessPoint(*inputs.processFields, inputs.cellPlasticDamages, inputs.vertexCellIndices,
                                             inputs.barycentricWeights, true);
    if (resolvedProcessSampleOut != nullptr) {
        *resolvedProcessSampleOut = processSample;
    }
    if (resolvedProcessSampleValidOut != nullptr) {
        *resolvedProcessSampleValidOut = true;
    }

    bool hasNearbyWater = false;
    double waterSurfaceElevationMeters = 0.0;
    double wetDomainWeight = 0.0;
    double significantWaveHeightMeters = 0.0;
    if (inputs.hasAuthoritativeSurfaceWater && inputs.hydrosphere != nullptr &&
        inputs.hydrosphere->cellWaterDepthMeters.size() == cellCount &&
        inputs.hydrosphere->cellWaterSurfaceElevationMeters.size() == cellCount) {
        const detail::ResolvedHydrosphereWetBasin wetBasin = detail::resolveHydrosphereWetBasin(
            *inputs.hydrosphere, inputs.vertexCellIndices, inputs.barycentricWeights, false);
        if (wetBasin.valid) {
            hasNearbyWater = true;
            waterSurfaceElevationMeters = wetBasin.localWaterSurfaceElevationMeters;
            wetDomainWeight = wetBasin.wetDomainWeight;
            significantWaveHeightMeters = interpolateWetCornerSignificantWaveHeightMeters(
                *inputs.hydrosphere, inputs.vertexCellIndices, wetBasin.activeBasinWeights, wetBasin.wetWeightSum);
        }
    }

    const double macroElevationMeters = elevationMetersInOut;
    const glm::dvec2 macroGradientEastNorth{
        static_cast<double>(processSample.topographicGradientEast),
        static_cast<double>(processSample.topographicGradientNorth),
    };
    const double elevationAboveWaterMeters =
        hasNearbyWater ? (macroElevationMeters - waterSurfaceElevationMeters) : macroElevationMeters;

    // Stage 1 (T3A): Tectonic fold-and-thrust mountains, extensional rift horsts, fault scarps, and continental shield.
    const TectonicLandformSample tectonic = evaluateTectonicMountainRelief(TectonicLandformQuery{
        .unitDirection = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .macroElevationMeters = macroElevationMeters,
        .elevationAboveWaterMeters = elevationAboveWaterMeters,
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .processSample = processSample,
        .crustalThicknessMeters = static_cast<double>(processSample.crustalThicknessMeters),
        .deviatoricShearRatePerSecond = static_cast<double>(processSample.deviatoricShearRatePerSecond),
        .principalStrikeEast = static_cast<double>(processSample.principalStrikeEast),
        .principalStrikeNorth = static_cast<double>(processSample.principalStrikeNorth),
        .scarpPolarityCrossStrike = static_cast<double>(processSample.scarpPolarityCrossStrike),
        .topographicGradientEast = macroGradientEastNorth.x,
        .topographicGradientNorth = macroGradientEastNorth.y,
    });
    const double postTectonicElevationMeters = macroElevationMeters + tectonic.elevationDeltaMeters;
    const glm::dvec2 postTectonicGradientEastNorth = macroGradientEastNorth + tectonic.analyticalGradientEastNorth;

    // Stage 2 (T3B): Fluvial valleys, terraced canyons, glacial U-troughs, caprock ledges, and hillslope talus.
    const FluvialCanyonSample fluvial = evaluateFluvialCanyonAndTalusRelief(FluvialCanyonQuery{
        .unitDirection = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .preFluvialElevationMeters = postTectonicElevationMeters,
        .waterSurfaceElevationMeters = waterSurfaceElevationMeters,
        .hasNearbyWaterBaseLevel = hasNearbyWater,
        .preFluvialGradientEastNorth = postTectonicGradientEastNorth,
        .downhillFlowEastNorth = {static_cast<double>(processSample.downhillFlowEast),
                                  static_cast<double>(processSample.downhillFlowNorth)},
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .processSample = processSample,
        .hasSurfaceHydrosphere = inputs.processFields->hasSurfaceHydrosphere,
    });
    const double postFluvialElevationMeters = postTectonicElevationMeters + fluvial.elevationDeltaMeters;
    const glm::dvec2 postFluvialGradientEastNorth = postTectonicGradientEastNorth + fluvial.analyticalGradientEastNorth;

    // Stage 3 (T3C): Coastal beaches, wave-cut sea cliffs, wind-sculpted aeolian dunes, and bedrock yardangs.
    const CoastalAndAeolianLandformSample coastalAeolian = evaluateCoastalAndAeolianRelief(CoastalAndAeolianReliefQuery{
        .surfaceDirectionUnit = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .preCoastalElevationMeters = postFluvialElevationMeters,
        .waterSurfaceElevationMeters = waterSurfaceElevationMeters,
        .preCoastalGradientEast = postFluvialGradientEastNorth.x,
        .preCoastalGradientNorth = postFluvialGradientEastNorth.y,
        .significantWaveHeightMeters = significantWaveHeightMeters,
        .wetDomainWeight = wetDomainWeight,
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .snowIceCover = static_cast<double>(processSample.equilibriumSnowIceFraction),
        .windEastMetersPerSecond = static_cast<double>(processSample.windEastMetersPerSecond),
        .windNorthMetersPerSecond = static_cast<double>(processSample.windNorthMetersPerSecond),
        .aerodynamicDragLengthMeters = static_cast<double>(processSample.aerodynamicDragLengthMeters),
        .hasNearbyWater = hasNearbyWater,
        .hasAtmosphere = inputs.processFields->hasAtmosphere,
        .process = processSample,
    });
    const double finalElevationMeters = postFluvialElevationMeters + coastalAeolian.elevationDeltaMeters;
    const glm::dvec2 finalGradientEastNorth =
        postFluvialGradientEastNorth + glm::dvec2{coastalAeolian.gradientEast, coastalAeolian.gradientNorth};

    const float exposedBedrockBoost =
        std::max({tectonic.exposedBedrockBoost, fluvial.canyonWallExposure, coastalAeolian.seaCliffExposureWeight,
                  coastalAeolian.exposedBedrockBoost});
    const float talusApronWeight = std::max(tectonic.talusScreeHint, fluvial.talusApronWeight);
    const bool anyLandformActive =
        tectonic.elevationDeltaMeters != 0.0 || fluvial.elevationDeltaMeters != 0.0 ||
        coastalAeolian.elevationDeltaMeters != 0.0 || tectonic.analyticalGradientEastNorth.x != 0.0 ||
        tectonic.analyticalGradientEastNorth.y != 0.0 || fluvial.analyticalGradientEastNorth.x != 0.0 ||
        fluvial.analyticalGradientEastNorth.y != 0.0 || coastalAeolian.gradientEast != 0.0 ||
        coastalAeolian.gradientNorth != 0.0 || exposedBedrockBoost > 0.0f || talusApronWeight > 0.0f ||
        tectonic.fractureBrecciaWeight > 0.0f || fluvial.riparianWetnessBoost > 0.0f ||
        fluvial.alluvialFloorWeight > 0.0f || coastalAeolian.beachSandWeight > 0.0f ||
        coastalAeolian.shorePlatformWeight > 0.0f || coastalAeolian.duneSandWeight > 0.0f ||
        coastalAeolian.yardangScourWeight > 0.0f;
    if (!anyLandformActive) {
        return {};
    }

    elevationMetersInOut = finalElevationMeters;
    return MultiscaleLandformEvaluation{
        .elevationDeltaMeters = finalElevationMeters - macroElevationMeters,
        .combinedSlopeMagnitude = glm::length(finalGradientEastNorth),
        .exposedBedrockBoost = exposedBedrockBoost,
        .talusApronWeight = talusApronWeight,
        .fractureBrecciaWeight = tectonic.fractureBrecciaWeight,
        .riparianWetnessBoost = fluvial.riparianWetnessBoost,
        .alluvialFloorWeight = fluvial.alluvialFloorWeight,
        .beachSandWeight = coastalAeolian.beachSandWeight,
        .shorePlatformWeight = coastalAeolian.shorePlatformWeight,
        .duneSandWeight = coastalAeolian.duneSandWeight,
        .yardangScourWeight = coastalAeolian.yardangScourWeight,
        .applied = true,
    };
}

} // namespace derivean::engine::surfaceExplorer
