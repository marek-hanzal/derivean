// Cohesive ColumnContextClipmap cell sampler (371 lines): evaluates planetary/synthetic elevation, archetypes,
// geological stack recipe, stratigraphy horizons, surficial cover, fluid state, and tight GPU-matched Band A vertical
// margins into one 192-byte GPU cell.
#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/CheckPureSubmergedLiquidOcean.hpp"
#include "sparse-sdf/fn/ComputeClipmapBandAVerticalMargins.hpp"
#include "sparse-sdf/fn/PackColumnContextFluidChannels.hpp"
#include "sparse-sdf/fn/PrepareClipmapColumnStackSummary.hpp"
#include "sparse-sdf/fn/ResolveClipmapGeologicalStackRecipe.hpp"
#include "sparse-sdf/fn/ResolveColumnContextFluidState.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"
#include "terrain-archetypes/fn/ClassifyGeochemicalSurfaceMaterial.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/InternalLocalFeatureChannels.hpp"
#include "terrain-archetypes/fn/InternalPreservedImpactBasinRelief.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>

namespace derivean::terrain::sparseSdf {

EvaluatedColumnContextSample sampleColumnContextClipmapCell(
    double eastMeters, double southMeters, float cellSpacingMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, bool hasValidPlanetary,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState, std::uint32_t& triangleHintInOut,
    engine::terrainArchetypes::DirectColumnTriangleCache& triangleCache,
    std::span<const CachedVoronoiColumnStratigraphyHot> cachedStratigraphyByColumn, bool skipBandARecipeAndStratigraphy,
    BaselineColumnFluidState* baselineFluidOut,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeLocalFlowOverlay,
    float effectiveElevationSpacingMeters, SubcellSamplingContext* subcellContextOut) noexcept {
    if (subcellContextOut != nullptr) {
        *subcellContextOut = SubcellSamplingContext{};
    }
    using namespace engine::terrainArchetypes;
    constexpr ArchetypeDebugSettings solidSettings{};
    const LiveArchetypeEvents liveEvents{};
    const core::Vector3Double unitDirection =
        detail::chartToUnitDirection(explorer, planetRadiusMeters, eastMeters, southMeters);
    const WorldArchetypeContext context =
        hasValidPlanetary
            ? sampleWorldArchetypeContextFromPlanetaryReliefDirect(*relief.planetaryCells, unitDirection,
                                                                   planetRadiusMeters, triangleHintInOut, nullptr,
                                                                   nullptr, &relief, liveEvents, &triangleCache)
            : sampleWorldArchetypeContextDirect(relief, unitDirection, planetRadiusMeters, triangleHintInOut,
                                                liveEvents, &triangleCache);
    RegionalArchetypeWeights weights{.isFallback = true};
    engine::multiscaleField::MultiscaleFieldContext multiscaleContext{};
    ArchetypeCachedPointSample cachedPoint{};
    double solidBedMeters = context.solidSeabedElevationMeters;
    ResolvedGeologicalStackRecipe resolvedRecipe{};
    bool pureSubmergedOcean = false;
    if (hasValidPlanetary) {
        // Sample the mean-preserving band-limited macro envelope at each ring's effective elevation lattice spacing
        // (floored at canonicalSurfaceBaseElevationFilterWidthMeters = 5.0 m so Rings 0..3 match CPU ground/collision
        // bit-for-bit while Rings 4..8 eliminate point-sample peak clipping and silhouette growth across approach).
        const float resolvedElevationSpacingMeters =
            effectiveElevationSpacingMeters > 0.0f ? effectiveElevationSpacingMeters : cellSpacingMeters;
        const double baseElevationFilterWidthMeters = std::max(canonicalSurfaceBaseElevationFilterWidthMeters,
                                                               static_cast<double>(resolvedElevationSpacingMeters));
        const double sanitizedWaterDepthMeters =
            engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(context.waterDepthMeters);
        const double sanitizedBaseElevationMeters =
            engine::terrainArchetypes::detail::sanitizeFiniteDouble(context.elevationMeters, 0.0);
        if (detail::isPureSubmergedLiquidOceanContext(context)) {
            pureSubmergedOcean = true;
            // Analytically exact LiquidWaterOcean=1.0 state: skips all 14 rotated 3D nonic multiscale potentials,
            // regional scoring, and recipe lookup with 100% bit-exact parity.
            weights.weights.fill(0.0f);
            weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)] = 1.0f;
            weights.primaryIdentifier = ArchetypeIdentifier::LiquidWaterOcean;
            weights.isFallback = false;
            if (sanitizedWaterDepthMeters >= seabedMicroReliefFadeDepthMeters ||
                baseElevationFilterWidthMeters >= 6.0) {
                solidBedMeters =
                    sanitizedBaseElevationMeters +
                    engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(context.liveDepositedThicknessMeters);
            } else {
                const ArchetypeLandCornerElevationSample elevationSample = evaluateArchetypeLandCornerElevationSample(
                    context.unitDirection, context, weights, 1.0, baseElevationFilterWidthMeters, nullptr, nullptr,
                    stratigraphyState, false, nullptr);
                if (elevationSample.valid) {
                    solidBedMeters = elevationSample.solidBedElevationMeters;
                }
            }
        } else {
            multiscaleContext = evaluateWorldArchetypeMultiscaleField(context);
            weights = evaluateRegionalArchetype(context, multiscaleContext, solidSettings, false);
            const ArchetypeLandCornerElevationSample elevationSample = evaluateArchetypeLandCornerElevationSample(
                context.unitDirection, context, weights, 1.0, baseElevationFilterWidthMeters, &cachedPoint, nullptr,
                stratigraphyState, false, &multiscaleContext);
            if (elevationSample.valid) {
                solidBedMeters = elevationSample.solidBedElevationMeters;
                if (subcellContextOut != nullptr) {
                    const double baseOffsetMeters =
                        sanitizedBaseElevationMeters +
                        engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(
                            context.liveDepositedThicknessMeters) +
                        engine::terrainArchetypes::detail::evaluatePreservedImpactBasinElevationDeltaMeters(
                            multiscaleContext.regional.preservedImpactBasinWeight,
                            multiscaleContext.regional.preservedImpactBasinRadiusMeters,
                            multiscaleContext.regional.preservedImpactBasinRadialNormalized);
                    *subcellContextOut = SubcellSamplingContext{
                        .worldContext = context,
                        .regionalWeights = weights,
                        .multiscaleContext = multiscaleContext,
                        .baseOffsetMeters = baseOffsetMeters,
                        .cornerReliefMeters = static_cast<float>(solidBedMeters - baseOffsetMeters),
                        .valid = true,
                    };
                }
            }
            if (!skipBandARecipeAndStratigraphy) {
                resolvedRecipe =
                    detail::resolveClipmapGeologicalStackRecipe(weights.primaryIdentifier, context, weights);
            }
        }
    }

    EvaluatedColumnContextSample output{};
    output.skipRecipeAndStratigraphy = skipBandARecipeAndStratigraphy;
    output.isPureSubmergedOcean = pureSubmergedOcean;
    const SharedColumnHorizonProfile* activeHorizonsPointer = nullptr;
    if (hasValidPlanetary && context.columnIndex < cachedStratigraphyByColumn.size()) {
        if (cachedStratigraphyByColumn[context.columnIndex].valid) {
            activeHorizonsPointer = &cachedStratigraphyByColumn[context.columnIndex].horizons;
        } else if (!skipBandARecipeAndStratigraphy &&
                   (weights.isFallback || weights.primaryIdentifier == ArchetypeIdentifier::LiquidWaterOcean) &&
                   !context.hasLiveDepositedMaterialOverride && !context.hasExplicitSurfaceOpticalOverride) {
            output.horizons = prepareColumnHorizonProfile(context, stratigraphyState);
            activeHorizonsPointer = &output.horizons;
        }
        if (!skipBandARecipeAndStratigraphy) {
            output.cachedStratigraphyColumnIndex = static_cast<std::int32_t>(context.columnIndex);
        }
    } else if (!skipBandARecipeAndStratigraphy) {
        output.horizons = prepareColumnHorizonProfile(context, stratigraphyState);
        activeHorizonsPointer = &output.horizons;
    }

    PreparedGeologicalColumnStack stack = detail::prepareClipmapColumnStackSummary(context, activeHorizonsPointer);
    if (cachedPoint.hasGeologicalFieldSample) {
        engine::terrainArchetypes::detail::applyGeologicalColumnMacroCoupling(cachedPoint.geologicalColumnMacroCoupling,
                                                                              stack);
    }
    output.hasActiveRecipe = !skipBandARecipeAndStratigraphy && resolvedRecipe.active;
    output.recipe = output.hasActiveRecipe ? resolvedRecipe.recipe : GeologicalStackRecipe{};

    const glm::dvec3 strikeWorld{stack.strikeAxisUnit.coordinateX, stack.strikeAxisUnit.coordinateY,
                                 stack.strikeAxisUnit.coordinateZ};
    const float strikeEast = static_cast<float>(glm::dot(strikeWorld, explorer.east));
    const float strikeSouth = static_cast<float>(glm::dot(strikeWorld, explorer.south));
    const glm::dvec3 windWorld{stack.prevailingWindAxisUnit.coordinateX, stack.prevailingWindAxisUnit.coordinateY,
                               stack.prevailingWindAxisUnit.coordinateZ};
    const float windEast = static_cast<float>(glm::dot(windWorld, explorer.east)) * stack.windAnisotropyStrength;
    const float windSouth = static_cast<float>(glm::dot(windWorld, explorer.south)) * stack.windAnisotropyStrength;

    glm::vec3 fallbackAlbedo = fallbackLinearAlbedoRgb;
    float fallbackRoughness = fallbackSurfaceRoughness;
    std::uint8_t fallbackMatterClass = hasValidPlanetary ? engine::surfaceExplorer::surfaceMatterClassIgneousGranite
                                                         : engine::surfaceExplorer::surfaceMatterClassSandAeolian;
    if (hasValidPlanetary && activeHorizonsPointer != nullptr && activeHorizonsPointer->horizonCount > 0U) {
        fallbackAlbedo = activeHorizonsPointer->horizons[0U].linearAlbedoRgb;
        fallbackRoughness = activeHorizonsPointer->horizons[0U].roughness;
        fallbackMatterClass = activeHorizonsPointer->horizons[0U].matterClass;
    }

    const double environmentalLapseRateKelvinPerMeter =
        hasValidPlanetary
            ? engine::surfaceExplorer::resolveSurfaceEnvironmentalLapseRateKelvinPerMeter(
                  relief.planetaryCells->processFields.valid ? relief.planetaryCells->processFields.hasAtmosphere
                                                             : true,
                  relief.planetaryCells->processFields.environmentalLapseRateKelvinPerMeter)
            : 0.0;

    const float moltenWeight = weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)];
    const bool isMolten =
        !weights.isFallback &&
        (weights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean || moltenWeight > 0.25f);
    ArchetypeFluidSample fluidSample{.isFallback = weights.isFallback};
    if (isMolten) {
        fallbackAlbedo = chilledSilicateCrustAlbedoRgb;
        fallbackRoughness = chilledSilicateCrustRoughness;
        fallbackMatterClass = engine::surfaceExplorer::surfaceMatterClassMoltenSilicateCrust;
        const LocalFeatureArchetypeResult moltenResult =
            engine::terrainArchetypes::detail::evaluateMoltenSilicateArchetype(
                context.worldPositionMeters, context.elevationMeters, context,
                std::max(0.25, static_cast<double>(cellSpacingMeters)));
        if (moltenResult.fluid.hasFluid) {
            fluidSample = moltenResult.fluid;
        }
    } else if (!weights.isFallback && weights.primaryIdentifier != ArchetypeIdentifier::LiquidWaterOcean &&
               cachedPoint.valid) {
        const core::Vector3Double worldPosition =
            core::scaleVector(context.unitDirection, planetRadiusMeters + solidBedMeters);
        const double upwardCosine = 1.0 / std::sqrt(1.0 + static_cast<double>(stack.localSlopeGradient) *
                                                              static_cast<double>(stack.localSlopeGradient));
        const ArchetypeThreeDimensionalDetailSample macroMatter =
            evaluateArchetypeThreeDimensionalSurfaceMatterFromCachedPoint(
                worldPosition, solidBedMeters, solidBedMeters, context.unitDirection, upwardCosine, context, weights,
                static_cast<double>(cellSpacingMeters), cachedPoint);
        ArchetypeVolumeSample volumeSample{
            .linearAlbedoRgb = macroMatter.linearAlbedoRgb,
            .roughness = macroMatter.roughness,
            .temperatureKelvin = static_cast<float>(
                std::max(context.surfaceTemperatureKelvin -
                             environmentalLapseRateKelvinPerMeter * (solidBedMeters - context.elevationMeters),
                         50.0)),
            .wetnessFraction = macroMatter.wetnessFraction,
            .primaryMatterClass = macroMatter.primaryMatterClass,
            .secondaryMatterClass = macroMatter.secondaryMatterClass,
            .secondaryMatterBlend = macroMatter.secondaryMatterBlend,
            .stratigraphicBandPhase = macroMatter.stratigraphicBandPhase,
            .snowIceCoverFraction = macroMatter.snowIceCoverFraction,
            .isFallbackGrey = false,
        };
        applyLiveSurficialArchetypeModifiers(context, weights, ArchetypeFluidSample{.isFallback = false}, volumeSample);
        fallbackAlbedo = volumeSample.linearAlbedoRgb;
        fallbackRoughness = volumeSample.roughness;
        fallbackMatterClass = volumeSample.primaryMatterClass;
        if (!context.hasLiveDepositedMaterialOverride && !context.hasExplicitSurfaceOpticalOverride &&
            volumeSample.snowIceCoverFraction < 0.35f) {
            const GeochemicalMaterialClassificationResult surficialClassification =
                classifySurficialCoverMaterial(context, multiscaleContext, fallbackMatterClass);
            if (surficialClassification.overriddenFromBaseline) {
                fallbackMatterClass = surficialClassification.primaryMatterClass;
                fallbackAlbedo = glm::mix(fallbackAlbedo, surficialClassification.linearAlbedoRgb, 0.55f);
                fallbackRoughness = std::lerp(fallbackRoughness, surficialClassification.roughness, 0.55f);
            }
        }
    } else if (context.hasLiveDepositedMaterialOverride) {
        fallbackAlbedo = context.liveDepositedLinearAlbedoRgb;
        fallbackRoughness = context.liveDepositedRoughness;
    } else if (context.hasExplicitSurfaceOpticalOverride) {
        fallbackAlbedo = context.explicitSurfaceLinearAlbedoRgb;
        const auto& explicitOptics = context.explicitSurfaceOpticalProperties;
        fallbackRoughness = std::clamp(explicitOptics.roughness, 0.08f, 0.98f);
        stack.liveWetnessFraction = std::max(stack.liveWetnessFraction, std::clamp(explicitOptics.wetness, 0.0f, 1.0f));
        const std::uint8_t exposedBedrockClass = engine::branchlessMath::selectBranchlessUint8(
            explicitOptics.mineralGrainScale >= 0.5f, engine::surfaceExplorer::surfaceMatterClassMaficCrystalline,
            engine::surfaceExplorer::surfaceMatterClassSandstoneSedimentary);
        const std::uint8_t nonBedrockClass = engine::branchlessMath::selectBranchlessUint8(
            explicitOptics.mineralGrainScale < 0.15f, engine::surfaceExplorer::surfaceMatterClassSandAeolian,
            engine::surfaceExplorer::surfaceMatterClassIgneousGranite);
        const std::uint8_t snowFreeClass = engine::branchlessMath::selectBranchlessUint8(
            explicitOptics.exposedBedrockStrata >= 0.5f, exposedBedrockClass, nonBedrockClass);
        fallbackMatterClass = engine::branchlessMath::selectBranchlessUint8(
            explicitOptics.snowIceCover >= 0.5f, engine::surfaceExplorer::surfaceMatterClassSnowFirn, snowFreeClass);
    }

    if (!fluidSample.hasFluid && context.hasWater && context.waterDepthMeters >= liquidWaterMinimumDepthMeters) {
        fluidSample = ArchetypeFluidSample{
            .hasFluid = true,
            .fluidSurfaceElevationMeters = context.waterSurfaceReferenceElevationMeters,
            .fluidDepthMeters = std::max(0.0, context.waterDepthMeters),
            .fluidTemperatureKelvin = static_cast<float>(context.surfaceTemperatureKelvin),
            .fluidMeltFraction = 0.0f,
            .coolingCrustSkinFraction = 0.0f,
            .surfaceIceCoverFraction = static_cast<float>(std::clamp(context.surfaceIceFraction, 0.0, 1.0)),
            .flowVelocityMetersPerSecond = static_cast<float>(std::max(0.0, context.liveFlowVelocityMetersPerSecond)),
            .opticalAbsorptionRgb = pureLiquidWaterOpticalAbsorptionRgb,
            .isFallback = false,
        };
    } else if (!fluidSample.hasFluid && !context.hasWater && cellSpacingMeters <= 96.0f &&
               regionalWeightsMayCarryTerrestrialChannelFluid(weights)) {
        // Keep terrestrial canyon rivers active out to Ring 5 (6.1 km) with a constant tile-edge budget so rivers
        // never terminate at 320-1,000 m and visibly grow forward in front of the camera during flight.
        constexpr std::int32_t constantRiverTileEdgeMeters = 256;
        fluidSample = evaluateTerrestrialArchetypeFluidFromCachedPoint(context.worldPositionMeters, context, weights,
                                                                       0.25, constantRiverTileEdgeMeters,
                                                                       cachedPoint.valid ? &cachedPoint : nullptr);
    }

    const detail::ResolvedColumnContextFluidState fluidState =
        detail::resolveColumnContextFluidState(explorer, context, stack, fluidSample, solidBedMeters, isMolten);
    const float stackWeight = (!skipBandARecipeAndStratigraphy && resolvedRecipe.active)
                                  ? std::clamp(resolvedRecipe.activeWeight, 0.0f, 1.0f)
                                  : 0.0f;
    output.cell = GpuColumnContextCell{
        .elevationAndWater = {static_cast<float>(solidBedMeters), static_cast<float>(stack.baseMacroElevationMeters),
                              static_cast<float>(fluidState.storedFluidSurfaceElevationMeters),
                              stack.localSlopeGradient},
        .axesChartVectors = {strikeEast, strikeSouth, windEast, windSouth},
        .tectonicAndClimate = {stack.effectiveStrainIntensity * stack.signedConvergenceDirection,
                               stack.effectiveBrittleDamage, stack.surfaceTemperatureKelvin,
                               stack.fabricAnisotropyStrength},
        .surficialThicknesses = {stack.soilThicknessMeters, stack.snowThicknessMeters, stack.vegetationCoverFactor,
                                 stack.liveWetnessFraction},
        .macroCoupling = {stack.localSurfaceFluidMask, stack.localSurfaceDebrisCoverFraction,
                          stack.localCryosphereIceMask, stack.localCryosphereCrevasseStrain},
        .gatesAndExposure = {stack.localSoilMantleRetentionFactor, stack.localDifferentialCarvingGate, stackWeight,
                             stack.erosionExposureIntensity},
        .fallbackOptics = {fallbackAlbedo.x, fallbackAlbedo.y, fallbackAlbedo.z, fallbackRoughness},
        .fluidOpticsAndVelocity = {fluidState.fluidOpticalAbsorption.x, fluidState.fluidOpticalAbsorption.y,
                                   fluidState.fluidOpticalAbsorption.z, fluidState.fluidFlowSpeed},
        .fluidWaveAndFlow = {fluidState.oceanWaveHeightMeters, fluidState.oceanWavePeriodSeconds,
                             fluidState.fluidDirectionEast, fluidState.fluidDirectionSouth},
        .fluidWetness = stack.localSurfaceFluidWetness,
        .waterDepthMeters =
            fluidState.emitActiveFluidSurface ? static_cast<float>(fluidState.resolvedFluidDepthMeters) : 0.0f,
        .strataPhasePrimary = static_cast<float>(stack.strataPhasePrimary),
        .fluidTemperatureKelvin = fluidState.fluidTemperatureKelvin,
        .packedFluidChannels = fluidState.packedFluidChannels,
        .packedMetadata = packColumnFallbackMatterClassBits(fallbackMatterClass) |
                          ((fluidState.columnFlags & sparseSdfColumnFlagsBitMask) << 24U),
        .clipmapSurfaceElevationMeters = fluidState.clipmapSurfaceElevationMeters,
        .clipmapSkinTemperatureKelvin = fluidState.clipmapSkinTemperatureKelvin,
    };

    if (baselineFluidOut != nullptr) {
        *baselineFluidOut = BaselineColumnFluidState{
            .solidBedElevationMeters = static_cast<float>(solidBedMeters),
            .baseMacroElevationMeters = static_cast<float>(stack.baseMacroElevationMeters),
            .fluidSurfaceElevationMeters = static_cast<float>(fluidState.storedFluidSurfaceElevationMeters),
            .waterDepthMeters =
                fluidState.emitActiveFluidSurface ? static_cast<float>(fluidState.resolvedFluidDepthMeters) : 0.0f,
            .surfaceTemperatureKelvin = stack.surfaceTemperatureKelvin,
            .fluidTemperatureKelvin = fluidState.fluidTemperatureKelvin,
            .oceanSignificantWaveHeightMeters = std::max(0.0f, context.oceanSignificantWaveHeightMeters),
            .oceanPeakWavePeriodSeconds = fluidState.oceanWavePeriodSeconds,
            .fluidDirectionEast = fluidState.fluidDirectionEast,
            .fluidDirectionSouth = fluidState.fluidDirectionSouth,
            .fluidFlowVelocityMetersPerSecond = fluidState.fluidFlowSpeed,
            .surfaceIceFraction = static_cast<float>(std::clamp(context.surfaceIceFraction, 0.0, 1.0)),
            .seaIceFreeboardDeltaMeters = static_cast<float>(std::max(0.0, context.seaIceFreeboardDeltaMeters)),
            .surfaceLiquidFraction = static_cast<float>(std::clamp(context.surfaceLiquidFraction, 0.0, 1.0)),
            .crustalTotalThicknessMeters = static_cast<float>(std::max(0.0, context.crustalTotalThicknessMeters)),
            .liveWaveExposureFraction = std::clamp(context.liveWaveExposureFraction, 0.0f, 1.0f),
            .liveBreakingFoamFraction = std::clamp(context.liveBreakingFoamFraction, 0.0f, 1.0f),
            .fluidWetness = stack.localSurfaceFluidWetness,
            .packedFluidChannels = fluidState.packedFluidChannels,
            .baseColumnFlags = fluidState.columnFlags,
            .clipmapSurfaceElevationMeters = fluidState.clipmapSurfaceElevationMeters,
            .clipmapSkinTemperatureKelvin = fluidState.clipmapSkinTemperatureKelvin,
            .hasWater = context.hasWater,
            .hasNearbyWaterSurface = context.hasNearbyWaterSurface,
            .isMolten = isMolten,
            .valid = true,
        };
        if (activeLocalFlowOverlay != nullptr) {
            static_cast<void>(updateColumnContextCellFluidOnly(output.cell, *baselineFluidOut, eastMeters, southMeters,
                                                               explorer, planetRadiusMeters, activeLocalFlowOverlay));
        }
    }

    const detail::ClipmapBandAVerticalMargins bandAMargins =
        detail::computeClipmapBandAVerticalMargins(stack, output.recipe, output.hasActiveRecipe, stackWeight);
    output.upwardMarginMeters = bandAMargins.upwardMarginMeters;
    output.downwardMarginMeters = bandAMargins.downwardMarginMeters;
    return output;
}

} // namespace derivean::terrain::sparseSdf
