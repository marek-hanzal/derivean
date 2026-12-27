#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"

#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-relief/fn/EvaluateVegetatedHillslopeRelief.hpp"
#include "surface-relief/fn/InternalMultiscaleStageQueries.hpp"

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

    // Single Source of Truth on full planetary snapshots: query the deterministic Regional Physical Landscape Solver
    // (tectonics, volcanism, FastScape drainage/canyons, glacial troughs, alluvial flats, Roering hillslopes/talus)
    // and apply only physical Stage 3 coastal & aeolian surficial laws on top.
    if (inputs.processFields->regionalLandscapeCache && inputs.processFields->regionalLandscapeCache->isValid()) {
        const regionalLandscape::RegionalLandscapeSample regional =
            inputs.processFields->regionalLandscapeCache->sample(
                inputs.surfaceDirectionUnit, regionalLandscape::RegionalLandscapeQueryContext{
                                                 .processFields = inputs.processFields,
                                                 .hydrosphere = inputs.hydrosphere,
                                                 .cellPlasticDamages = inputs.cellPlasticDamages,
                                                 .cellLiquidMassFractions = inputs.cellLiquidMassFractions,
                                                 .hasAuthoritativeSurfaceWater = inputs.hasAuthoritativeSurfaceWater,
                                                 .filterWidthMeters = inputs.filterWidthMeters,
                                             });
        if (!regional.applied && inputs.filterWidthMeters >= 7'500.0) {
            return {};
        }
        return detail::evaluateRegionalAndSurficialLandformRelief(inputs, base, regional, macroElevationMeters,
                                                                  macroGradientEastNorth, liquidMassFraction,
                                                                  elevationMetersInOut);
    }

    const double elevationAboveWaterMeters =
        base.hasNearbyWater ? (macroElevationMeters - base.waterSurfaceElevationMeters) : 1.0e6;
    const double referenceBaseElevationMeters = std::isfinite(inputs.processFields->referenceBaseElevationMeters)
                                                    ? inputs.processFields->referenceBaseElevationMeters
                                                    : 0.0;

    // Stage 1a (Constructive): Tectonic fold-and-thrust mountains, extensional rift horsts, fault scarps, and shields.
    const TectonicLandformSample tectonic = evaluateTectonicMountainRelief(
        detail::buildTectonicLandformQuery(inputs, base, macroElevationMeters, referenceBaseElevationMeters,
                                           elevationAboveWaterMeters, liquidMassFraction, macroGradientEastNorth));
    const double burialScale = detail::evaluateBedrockRoughnessBurialScale(
        processSample, inputs.processFields->hasAtmosphere, inputs.processFields->hasSurfaceHydrosphere);
    const double buriedLocalTectonicElevation =
        burialScale * (tectonic.elevationDeltaMeters - tectonic.basinFloorOffsetMeters);
    const glm::dvec2 buriedLocalTectonicGradient =
        burialScale * (tectonic.analyticalGradientEastNorth - tectonic.basinFloorOffsetGradientEastNorth);
    const double postTectonicElevationMeters =
        macroElevationMeters + tectonic.basinFloorOffsetMeters + buriedLocalTectonicElevation;
    const glm::dvec2 postTectonicGradientEastNorth =
        macroGradientEastNorth + tectonic.basinFloorOffsetGradientEastNorth + buriedLocalTectonicGradient;

    const double fluvialReferenceBaseLevelMeters =
        base.hasNearbyWater ? base.waterSurfaceElevationMeters
                            : (inputs.processFields->hasSurfaceHydrosphere ? referenceBaseElevationMeters : 0.0);

    // Stage 1b (Constructive): Sparse active volcanic shields, calderas, stratovolcanoes, and sector collapses.
    const GlacialAndVolcanicReliefSample volcanic =
        isConstructiveVolcanicReliefPotentiallyActive(processSample)
            ? evaluateConstructiveVolcanicRelief(detail::buildGlacialOrVolcanicReliefQuery(
                  inputs, base, postTectonicElevationMeters, macroElevationMeters, fluvialReferenceBaseLevelMeters,
                  liquidMassFraction, postTectonicGradientEastNorth))
            : GlacialAndVolcanicReliefSample{};
    const double preFluvialElevationMeters = postTectonicElevationMeters + volcanic.elevationDeltaMeters;
    const glm::dvec2 preFluvialGradientEastNorth = postTectonicGradientEastNorth + volcanic.analyticalGradientEastNorth;

    // Stage 2a (Destructive): Fluvial valleys, canyons, stratigraphy, and talus dissecting tectonic & volcanic relief.
    const FluvialCanyonSample fluvial = evaluateFluvialCanyonAndTalusRelief(detail::buildFluvialCanyonReliefQuery(
        inputs, base, preFluvialElevationMeters, fluvialReferenceBaseLevelMeters, liquidMassFraction,
        preFluvialGradientEastNorth, buriedLocalTectonicElevation, buriedLocalTectonicGradient));
    const double postFluvialElevationMeters = preFluvialElevationMeters + fluvial.elevationDeltaMeters;
    const glm::dvec2 postFluvialGradientEastNorth = preFluvialGradientEastNorth + fluvial.analyticalGradientEastNorth;

    // Stage 2b (Destructive): Alpine cirques, arêtes, pyramidal horns, drowned coastal fjords, and moraines.
    const GlacialAndVolcanicReliefSample glacial =
        isGlacialLandformReliefPotentiallyActive(processSample)
            ? evaluateGlacialLandformRelief(detail::buildGlacialOrVolcanicReliefQuery(
                  inputs, base, postFluvialElevationMeters, macroElevationMeters, fluvialReferenceBaseLevelMeters,
                  liquidMassFraction, postFluvialGradientEastNorth))
            : GlacialAndVolcanicReliefSample{};
    const double preCoastalElevationMeters = postFluvialElevationMeters + glacial.elevationDeltaMeters;
    const glm::dvec2 preCoastalGradientEastNorth = postFluvialGradientEastNorth + glacial.analyticalGradientEastNorth;

    // Stage 3 (Surficial): Coastal beaches, wave-cut sea cliffs, wind-sculpted aeolian dunes, and bedrock yardangs.
    const CoastalAndAeolianLandformSample coastalAeolian =
        evaluateCoastalAndAeolianRelief(detail::buildCoastalAndAeolianReliefQuery(
            inputs, base, preCoastalElevationMeters, liquidMassFraction, preCoastalGradientEastNorth));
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
        std::max({tectonic.exposedBedrockBoost * tectonicOpticalRetention, volcanic.exposedBedrockBoost,
                  fluvial.canyonWallExposure, glacial.exposedBedrockBoost, coastalAeolian.seaCliffExposureWeight,
                  coastalAeolian.exposedBedrockBoost});
    const float talusApronWeight =
        std::max(tectonic.talusScreeHint * tectonicOpticalRetention, fluvial.talusApronWeight);
    const bool anyLandformActive =
        tectonic.elevationDeltaMeters != 0.0 || volcanic.applied || fluvial.elevationDeltaMeters != 0.0 ||
        glacial.applied || coastalAeolian.elevationDeltaMeters != 0.0 ||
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
        .tectonicElevationDeltaMeters = postTectonicElevationMeters - macroElevationMeters,
        .fluvialElevationDeltaMeters = fluvial.elevationDeltaMeters,
        .glacialVolcanicElevationDeltaMeters = volcanic.elevationDeltaMeters + glacial.elevationDeltaMeters,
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
        .glacialCirqueWallWeight = glacial.glacialCirqueWallWeight,
        .glacialMoraineWeight = glacial.glacialMoraineWeight,
        .volcanicConeWeight = volcanic.volcanicConeWeight,
        .volcanicCalderaWeight = volcanic.volcanicCalderaWeight,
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
