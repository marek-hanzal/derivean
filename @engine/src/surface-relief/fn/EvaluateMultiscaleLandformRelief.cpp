#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"

#include "surface-relief/fn/EvaluateCoastalAndAeolianRelief.hpp"
#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"
#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "surface-relief/fn/EvaluateVegetatedHillslopeRelief.hpp"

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
    const detail::ResolvedMultiscaleBaseContext base = detail::resolveMultiscaleBaseContext(
        inputs, cellCount, resolvedProcessSampleOut, resolvedProcessSampleValidOut);
    const SurfaceProcessPointSample& processSample = base.processSample;
    const double macroElevationMeters = elevationMetersInOut;
    const glm::dvec2 macroGradientEastNorth{processSample.topographicGradientEast,
                                            processSample.topographicGradientNorth};
    const double elevationAboveWaterMeters =
        base.hasNearbyWater ? (macroElevationMeters - base.waterSurfaceElevationMeters) : 1.0e6;
    const double referenceBaseElevationMeters = std::isfinite(inputs.processFields->referenceBaseElevationMeters)
                                                    ? inputs.processFields->referenceBaseElevationMeters
                                                    : 0.0;

    // Stage 1 (T3A): Tectonic fold-and-thrust mountains, extensional rift horsts, fault scarps, and craton shields.
    const TectonicLandformSample tectonic = evaluateTectonicMountainRelief(TectonicLandformQuery{
        .unitDirection = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .macroElevationMeters = macroElevationMeters - referenceBaseElevationMeters,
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
    const double buriedLocalTectonicElevation =
        burialScale * (tectonic.elevationDeltaMeters - tectonic.basinFloorOffsetMeters);
    const glm::dvec2 buriedLocalTectonicGradient =
        burialScale * (tectonic.analyticalGradientEastNorth - tectonic.basinFloorOffsetGradientEastNorth);
    const double preFluvialElevationMeters =
        macroElevationMeters + tectonic.basinFloorOffsetMeters + buriedLocalTectonicElevation;
    const glm::dvec2 preFluvialGradientEastNorth =
        macroGradientEastNorth + tectonic.basinFloorOffsetGradientEastNorth + buriedLocalTectonicGradient;

    // Stage 2 (T3B): Fluvial valleys, differential stratigraphy canyons, glacial troughs, and hillslope talus.
    const double fluvialReferenceBaseLevelMeters =
        base.hasNearbyWater ? base.waterSurfaceElevationMeters
                            : (inputs.processFields->hasSurfaceHydrosphere ? referenceBaseElevationMeters : 0.0);
    const FluvialCanyonSample fluvial = evaluateFluvialCanyonAndTalusRelief(FluvialCanyonQuery{
        .unitDirection = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .preFluvialElevationMeters = preFluvialElevationMeters,
        .waterSurfaceElevationMeters = fluvialReferenceBaseLevelMeters,
        .hasNearbyWaterBaseLevel = base.hasNearbyWater,
        .preFluvialGradientEastNorth = preFluvialGradientEastNorth,
        .downhillFlowEastNorth = {processSample.downhillFlowEast, processSample.downhillFlowNorth},
        .useGradientFlowFallback = false,
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .processSample = processSample,
        .hasSurfaceHydrosphere = inputs.processFields->hasSurfaceHydrosphere,
        .aggradableLocalTectonicMeters = buriedLocalTectonicElevation,
        .aggradableLocalTectonicGradientEastNorth = buriedLocalTectonicGradient,
    });
    const double postFluvialElevationMeters = preFluvialElevationMeters + fluvial.elevationDeltaMeters;
    const glm::dvec2 postFluvialGradientEastNorth = preFluvialGradientEastNorth + fluvial.analyticalGradientEastNorth;

    // Stage 2b: Alpine cirques/arêtes/horns/drowned fjords/moraines and constructive volcanic edifices.
    GlacialAndVolcanicReliefSample glacialVolcanic{};
    if (isGlacialOrVolcanicReliefPotentiallyActive(processSample)) {
        glacialVolcanic = evaluateGlacialAndVolcanicRelief(GlacialAndVolcanicReliefQuery{
            .unitDirection = inputs.surfaceDirectionUnit,
            .planetRadiusMeters = inputs.planetRadiusMeters,
            .planetSeed = inputs.planetSeed,
            .preElevationMeters = postFluvialElevationMeters,
            .macroBaseElevationMeters = macroElevationMeters,
            .waterSurfaceElevationMeters = fluvialReferenceBaseLevelMeters,
            .wetWeightSum = base.wetWeightSum,
            .wetDomainWeight = base.wetDomainWeight,
            .environmentalLapseRateKelvinPerMeter = inputs.processFields->environmentalLapseRateKelvinPerMeter,
            .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
            .liquidMassFraction = liquidMassFraction,
            .preGradientEastNorth = postFluvialGradientEastNorth,
            .processSample = processSample,
        });
    }
    const double preCoastalElevationMeters = postFluvialElevationMeters + glacialVolcanic.elevationDeltaMeters;
    const glm::dvec2 preCoastalGradientEastNorth =
        postFluvialGradientEastNorth + glacialVolcanic.analyticalGradientEastNorth;

    // Stage 3 (T3C): Coastal beaches, wave-cut sea cliffs, wind-sculpted aeolian dunes, and bedrock yardangs.
    const CoastalAndAeolianLandformSample coastalAeolian = evaluateCoastalAndAeolianRelief(CoastalAndAeolianReliefQuery{
        .surfaceDirectionUnit = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .preCoastalElevationMeters = preCoastalElevationMeters,
        .waterSurfaceElevationMeters = base.waterSurfaceElevationMeters,
        .preCoastalGradientEast = preCoastalGradientEastNorth.x,
        .preCoastalGradientNorth = preCoastalGradientEastNorth.y,
        .significantWaveHeightMeters = base.significantWaveHeightMeters,
        .wetDomainWeight = base.wetDomainWeight,
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .snowIceCover = static_cast<double>(processSample.equilibriumSnowIceFraction),
        .windEastMetersPerSecond = static_cast<double>(processSample.windEastMetersPerSecond),
        .windNorthMetersPerSecond = static_cast<double>(processSample.windNorthMetersPerSecond),
        .aerodynamicDragLengthMeters = static_cast<double>(processSample.aerodynamicDragLengthMeters),
        .hasNearbyWater = base.hasNearbyWater,
        .hasAtmosphere = inputs.processFields->hasAtmosphere,
        .process = processSample,
    });
    const double finalElevationMeters = preCoastalElevationMeters + coastalAeolian.elevationDeltaMeters;
    const glm::dvec2 finalGradientEastNorth =
        preCoastalGradientEastNorth + glm::dvec2{coastalAeolian.gradientEast, coastalAeolian.gradientNorth};

    const double localTerrainSlope =
        std::max(glm::length(preFluvialGradientEastNorth), glm::length(finalGradientEastNorth));
    const double vegetatedMantleSmoothing =
        evaluateVegetatedHillslopeSmoothingContext(processSample, static_cast<double>(fluvial.canyonWallExposure), 0.0,
                                                   localTerrainSlope)
            .soilMantleSmoothingWeight;
    const float tectonicOpticalRetention = static_cast<float>(std::clamp(
        burialScale * (1.0 - fluvial.appliedAggradationWeight) * (1.0 - 0.50 * vegetatedMantleSmoothing), 0.0, 1.0));
    const float tectonicFractureBrecciaWeight = tectonic.fractureBrecciaWeight * tectonicOpticalRetention;
    const float exposedBedrockBoost =
        std::max({tectonic.exposedBedrockBoost * tectonicOpticalRetention, fluvial.canyonWallExposure,
                  glacialVolcanic.exposedBedrockBoost, coastalAeolian.seaCliffExposureWeight,
                  coastalAeolian.exposedBedrockBoost});
    const float talusApronWeight =
        std::max(tectonic.talusScreeHint * tectonicOpticalRetention, fluvial.talusApronWeight);
    const bool anyLandformActive =
        tectonic.elevationDeltaMeters != 0.0 || fluvial.elevationDeltaMeters != 0.0 || glacialVolcanic.applied ||
        coastalAeolian.elevationDeltaMeters != 0.0 ||
        glm::dot(tectonic.analyticalGradientEastNorth, tectonic.analyticalGradientEastNorth) > 0.0 ||
        glm::dot(fluvial.analyticalGradientEastNorth, fluvial.analyticalGradientEastNorth) > 0.0 ||
        coastalAeolian.gradientEast != 0.0 || coastalAeolian.gradientNorth != 0.0 || exposedBedrockBoost > 0.0f ||
        talusApronWeight > 0.0f || tectonicFractureBrecciaWeight > 0.0f || fluvial.riparianWetnessBoost > 0.0f ||
        fluvial.alluvialFloorWeight > 0.0f || coastalAeolian.beachSandWeight > 0.0f ||
        coastalAeolian.shorePlatformWeight > 0.0f || coastalAeolian.duneSandWeight > 0.0f ||
        coastalAeolian.yardangScourWeight > 0.0f;
    if (!anyLandformActive) {
        return {};
    }

    elevationMetersInOut = finalElevationMeters;
    return MultiscaleLandformEvaluation{
        .elevationDeltaMeters = finalElevationMeters - macroElevationMeters,
        .tectonicElevationDeltaMeters = preFluvialElevationMeters - macroElevationMeters,
        .fluvialElevationDeltaMeters = fluvial.elevationDeltaMeters,
        .glacialVolcanicElevationDeltaMeters = glacialVolcanic.elevationDeltaMeters,
        .coastalAeolianElevationDeltaMeters = coastalAeolian.elevationDeltaMeters,
        .combinedSlopeMagnitude = glm::length(finalGradientEastNorth),
        .preBenchSlopeMagnitude = glm::length(finalGradientEastNorth - fluvial.stratigraphicBenchGradientEastNorth),
        .exposedBedrockBoost = exposedBedrockBoost,
        .canyonWallExposure = fluvial.canyonWallExposure,
        .seaCliffExposureWeight = coastalAeolian.seaCliffExposureWeight,
        .talusApronWeight = talusApronWeight,
        .fractureBrecciaWeight = tectonicFractureBrecciaWeight,
        .riparianWetnessBoost = fluvial.riparianWetnessBoost,
        .alluvialFloorWeight = fluvial.alluvialFloorWeight,
        .beachSandWeight = coastalAeolian.beachSandWeight,
        .shorePlatformWeight = coastalAeolian.shorePlatformWeight,
        .duneSandWeight = coastalAeolian.duneSandWeight,
        .yardangScourWeight = coastalAeolian.yardangScourWeight,
        .glacialCirqueWallWeight = glacialVolcanic.glacialCirqueWallWeight,
        .glacialMoraineWeight = glacialVolcanic.glacialMoraineWeight,
        .volcanicConeWeight = glacialVolcanic.volcanicConeWeight,
        .volcanicCalderaWeight = glacialVolcanic.volcanicCalderaWeight,
        .sedimentaryBedResistance = fluvial.sedimentaryBedResistance,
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
    if (inputs.surfaceTemperatureKelvin >= 1'100.0 ||
        isDeepSubmergedAbyssalHydrosphereBed(inputs.hydrosphere, inputs.hasAuthoritativeSurfaceWater,
                                             inputs.vertexCellIndices, inputs.barycentricWeights,
                                             elevationMetersInOut)) {
        return {};
    }
    double liquidMassFraction = 0.0;
    if (inputs.cellLiquidMassFractions.size() == cellCount) {
        liquidMassFraction = detail::interpolateClampedUnitTriangleField(
            inputs.cellLiquidMassFractions, inputs.vertexCellIndices, inputs.barycentricWeights);
        if (liquidMassFraction >= 0.05) {
            return {};
        }
    }
    return evaluateActiveMultiscaleLandformRelief(inputs, elevationMetersInOut, liquidMassFraction, cellCount,
                                                  resolvedProcessSampleOut, resolvedProcessSampleValidOut);
}

} // namespace derivean::engine::surfaceExplorer
