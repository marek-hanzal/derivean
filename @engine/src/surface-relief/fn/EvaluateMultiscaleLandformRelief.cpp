#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"

#include "surface-relief/constant/FluvialCanyonConstants.hpp"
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
namespace {

#if defined(__clang__) || defined(__GNUC__)
__attribute__((noinline))
#endif
MultiscaleLandformEvaluation evaluateActiveMultiscaleLandformRelief(const MultiscaleLandformReliefInputs& inputs,
                                                                    double& elevationMetersInOut,
                                                                    double liquidMassFraction, std::size_t cellCount,
                                                                    SurfaceProcessPointSample* resolvedProcessSampleOut,
                                                                    bool* resolvedProcessSampleValidOut) noexcept {
    // Resolve continuous interpolated process fields ONCE with 3D spherical vector/nematic transport (bit-exact across
    // SingleDelaunayTriangleRegion and general Delaunay paths) and export for reuse by geological surface optics.
    const bool hasCornerDirections = inputs.vertexCellIndices[0U] < inputs.cellDirections.size() &&
                                     inputs.vertexCellIndices[1U] < inputs.cellDirections.size() &&
                                     inputs.vertexCellIndices[2U] < inputs.cellDirections.size();
    std::array<glm::dvec3, 3U> cornerDirections{};
    if (hasCornerDirections) {
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const auto& direction = inputs.cellDirections[inputs.vertexCellIndices[corner]];
            cornerDirections[corner] = {direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        }
    }
    const SurfaceProcessPointSample processSample =
        inputs.cachedProcessCorners != nullptr
            ? interpolateSurfaceProcessCornerSamples(*inputs.cachedProcessCorners, inputs.barycentricWeights, true,
                                                     hasCornerDirections ? &cornerDirections : nullptr,
                                                     hasCornerDirections ? &inputs.surfaceDirectionUnit : nullptr)
            : interpolateSurfaceProcessPoint(*inputs.processFields, inputs.cellPlasticDamages, inputs.vertexCellIndices,
                                             inputs.barycentricWeights, true, inputs.cellDirections,
                                             hasCornerDirections ? &inputs.surfaceDirectionUnit : nullptr);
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
        hasNearbyWater ? (macroElevationMeters - waterSurfaceElevationMeters) : 1.0e6;
    const double referenceBaseElevationMeters = std::isfinite(inputs.processFields->referenceBaseElevationMeters)
                                                    ? inputs.processFields->referenceBaseElevationMeters
                                                    : 0.0;
    const double datumRelativeElevationMeters = macroElevationMeters - referenceBaseElevationMeters;

    // Stage 1 (T3A): Tectonic fold-and-thrust mountains, extensional rift horsts, fault scarps, and continental shield.
    const TectonicLandformSample tectonic = evaluateTectonicMountainRelief(TectonicLandformQuery{
        .unitDirection = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .macroElevationMeters = datumRelativeElevationMeters,
        .elevationAboveWaterMeters = elevationAboveWaterMeters,
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .processSample = processSample,
        .crustalThicknessMeters = static_cast<double>(processSample.crustalThicknessMeters),
        .deviatoricShearRatePerSecond = static_cast<double>(processSample.deviatoricShearRatePerSecond),
        .principalStrikeEast = static_cast<double>(processSample.principalStrikeEast),
        .principalStrikeNorth = static_cast<double>(processSample.principalStrikeNorth),
        .principalStrikeCoherence = static_cast<double>(processSample.principalStrikeCoherence),
        .scarpPolarityCrossStrike = static_cast<double>(processSample.scarpPolarityCrossStrike),
        .topographicGradientEast = macroGradientEastNorth.x,
        .topographicGradientNorth = macroGradientEastNorth.y,
    });
    const double burialScale = detail::evaluateBedrockRoughnessBurialScale(
        processSample, inputs.processFields->hasAtmosphere, inputs.processFields->hasSurfaceHydrosphere);
    const double buriedTectonicElevation = burialScale * tectonic.elevationDeltaMeters;
    const glm::dvec2 buriedTectonicGradient = burialScale * tectonic.analyticalGradientEastNorth;

    // Stage 2 (T3B): Fluvial valleys, terraced canyons, glacial U-troughs, caprock ledges, and hillslope talus.
    const double fluvialReferenceBaseLevelMeters =
        hasNearbyWater ? waterSurfaceElevationMeters
                       : (inputs.processFields->hasSurfaceHydrosphere ? referenceBaseElevationMeters : 0.0);
    const FluvialCanyonSample fluvial = evaluateFluvialCanyonAndTalusRelief(FluvialCanyonQuery{
        .unitDirection = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .preFluvialElevationMeters = macroElevationMeters + buriedTectonicElevation,
        .waterSurfaceElevationMeters = fluvialReferenceBaseLevelMeters,
        .hasNearbyWaterBaseLevel = hasNearbyWater,
        .preFluvialGradientEastNorth = macroGradientEastNorth + buriedTectonicGradient,
        .downhillFlowEastNorth = {processSample.downhillFlowEast, processSample.downhillFlowNorth},
        .useGradientFlowFallback = false,
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .processSample = processSample,
        .hasSurfaceHydrosphere = inputs.processFields->hasSurfaceHydrosphere,
    });
    // Exact product-rule alluvial aggradation inside humid flat valley floors damps upstream T3A relief smoothly.
    double aggradedTectonicElevation = buriedTectonicElevation;
    glm::dvec2 aggradedTectonicGradient = buriedTectonicGradient;
    detail::applyAlluvialValleyFloorAggradation(
        fluvial.valleyFloorFlattening, fluvial.valleyFloorFlatteningGradientEastNorth, hasNearbyWater,
        elevationAboveWaterMeters, macroGradientEastNorth, fluvialCanyon::valleyFloorAggradationAttenuation,
        aggradedTectonicElevation, aggradedTectonicGradient);
    const double postFluvialElevationMeters =
        macroElevationMeters + aggradedTectonicElevation + fluvial.elevationDeltaMeters;
    const glm::dvec2 postFluvialGradientEastNorth =
        macroGradientEastNorth + aggradedTectonicGradient + fluvial.analyticalGradientEastNorth;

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
        coastalAeolian.elevationDeltaMeters != 0.0 ||
        glm::dot(tectonic.analyticalGradientEastNorth, tectonic.analyticalGradientEastNorth) > 0.0 ||
        glm::dot(fluvial.analyticalGradientEastNorth, fluvial.analyticalGradientEastNorth) > 0.0 ||
        coastalAeolian.gradientEast != 0.0 || coastalAeolian.gradientNorth != 0.0 || exposedBedrockBoost > 0.0f ||
        talusApronWeight > 0.0f || tectonic.fractureBrecciaWeight > 0.0f || fluvial.riparianWetnessBoost > 0.0f ||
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
        .canyonWallExposure = fluvial.canyonWallExposure,
        .seaCliffExposureWeight = coastalAeolian.seaCliffExposureWeight,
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

} // namespace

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

    // Ultra-fast zero-spill early-out guards: molten silicate crust and deep abyssal ocean (> 510 m below waterline).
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
    return evaluateActiveMultiscaleLandformRelief(inputs, elevationMetersInOut, liquidMassFraction, cellCount,
                                                  resolvedProcessSampleOut, resolvedProcessSampleValidOut);
}

} // namespace derivean::engine::surfaceExplorer
