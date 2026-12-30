// Cohesive 2D ColumnContextClipmap cell sampler & fast in-place local-flow fluid updater (696 lines): evaluates
// authoritative planetary relief, Band A GeologicalStackRecipe + cached Voronoi 16-horizon stratigraphy, Band B macro
// optics, ocean/terrestrial/molten FluidChannel state, and zero-walk in-place local-flow SWE fluid updates.
#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/InternalLocalFlowBilinearStencil.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/InternalLocalFeatureChannels.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::render::sparseSdf {
namespace {

constexpr float clipmapThermalEmissionThresholdKelvin = 650.0f;
constexpr float opaqueMeltFractionThreshold = 0.05f;

[[nodiscard]] core::Vector3Double chartToUnitDirection(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                       double planetRadiusMeters, double eastMeters,
                                                       double southMeters) noexcept {
    const glm::dvec3 unit = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
    return {unit.x, unit.y, unit.z};
}

void projectWorldDirectionToChart(const glm::dvec3& worldDirection,
                                  const engine::surfaceExplorer::SurfaceExplorer& explorer, float& eastOut,
                                  float& southOut) noexcept {
    const double east = glm::dot(worldDirection, explorer.east);
    const double south = glm::dot(worldDirection, explorer.south);
    const double length = std::hypot(east, south);
    if (length > 1.0e-6) {
        eastOut = static_cast<float>(east / length);
        southOut = static_cast<float>(south / length);
    }
}

[[nodiscard]] std::uint32_t packUnorm8x4FluidChannels(float channel0, float channel1, float channel2,
                                                      float channel3) noexcept {
    const auto quantize = [](float value) noexcept -> std::uint32_t {
        return static_cast<std::uint32_t>(std::lround(std::clamp(value, 0.0f, 1.0f) * 255.0f)) & 0xFFU;
    };
    return quantize(channel0) | (quantize(channel1) << 8U) | (quantize(channel2) << 16U) | (quantize(channel3) << 24U);
}

} // namespace

EvaluatedColumnContextSample sampleColumnContextClipmapCell(
    double eastMeters, double southMeters, float cellSpacingMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, bool hasValidPlanetary,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState, std::uint32_t& triangleHintInOut,
    engine::terrainArchetypes::DirectColumnTriangleCache& triangleCache,
    std::span<const CachedVoronoiColumnStratigraphy> cachedStratigraphyByColumn, bool skipBandARecipeAndStratigraphy,
    BaselineColumnFluidState* baselineFluidOut,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeLocalFlowOverlay) noexcept {
    using namespace engine::terrainArchetypes;
    constexpr ArchetypeDebugSettings solidSettings{};
    const LiveArchetypeEvents liveEvents{};
    const core::Vector3Double unitDirection =
        chartToUnitDirection(explorer, planetRadiusMeters, eastMeters, southMeters);
    const WorldArchetypeContext context =
        hasValidPlanetary
            ? sampleWorldArchetypeContextFromPlanetaryReliefDirect(*relief.planetaryCells, unitDirection,
                                                                   planetRadiusMeters, triangleHintInOut, nullptr,
                                                                   nullptr, &relief, liveEvents, &triangleCache)
            : sampleWorldArchetypeContextDirect(relief, unitDirection, planetRadiusMeters, triangleHintInOut,
                                                liveEvents, &triangleCache);
    RegionalArchetypeWeights weights{.isFallback = true};
    ArchetypeCachedPointSample cachedPoint{};
    double solidBedMeters = context.solidSeabedElevationMeters;
    ResolvedGeologicalStackRecipe resolvedRecipe{};
    if (hasValidPlanetary) {
        weights = evaluateRegionalArchetype(context, solidSettings, false);
        const ArchetypeLandCornerElevationSample elevationSample = evaluateArchetypeLandCornerElevationSample(
            context.unitDirection, context, weights, 1.0, static_cast<double>(cellSpacingMeters), &cachedPoint, nullptr,
            stratigraphyState, false);
        if (elevationSample.valid) {
            solidBedMeters = elevationSample.solidBedElevationMeters;
        }
        if (!skipBandARecipeAndStratigraphy) {
            resolvedRecipe = resolveArchetypeGeologicalStackRecipe(weights.primaryIdentifier, context, weights);
        }
    }

    EvaluatedColumnContextSample output{};
    output.skipRecipeAndStratigraphy = skipBandARecipeAndStratigraphy;
    const SharedColumnHorizonProfile* activeHorizonsPointer = nullptr;
    if (hasValidPlanetary && context.columnIndex < cachedStratigraphyByColumn.size() &&
        cachedStratigraphyByColumn[context.columnIndex].valid) {
        activeHorizonsPointer = &cachedStratigraphyByColumn[context.columnIndex].horizons;
        if (!skipBandARecipeAndStratigraphy) {
            output.cachedStratigraphyColumnIndex = static_cast<std::int32_t>(context.columnIndex);
        }
    } else if (!skipBandARecipeAndStratigraphy) {
        output.horizons = prepareColumnHorizonProfile(context, stratigraphyState);
        activeHorizonsPointer = &output.horizons;
    }

    PreparedGeologicalColumnStack stack = prepareGeologicalColumnStackWithHorizons(context, activeHorizonsPointer);
    if (cachedPoint.hasGeologicalFieldSample) {
        detail::applyGeologicalColumnMacroCoupling(cachedPoint.geologicalColumnMacroCoupling, stack);
    }
    output.recipe =
        (!skipBandARecipeAndStratigraphy && resolvedRecipe.active) ? resolvedRecipe.recipe : GeologicalStackRecipe{};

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
                std::max(context.surfaceTemperatureKelvin - 0.0065 * (solidBedMeters - context.elevationMeters), 50.0)),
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
    } else if (context.hasLiveDepositedMaterialOverride) {
        fallbackAlbedo = context.liveDepositedLinearAlbedoRgb;
        fallbackRoughness = context.liveDepositedRoughness;
    } else if (context.hasExplicitSurfaceOpticalOverride) {
        fallbackAlbedo = context.explicitSurfaceLinearAlbedoRgb;
        const auto& explicitOptics = context.explicitSurfaceOpticalProperties;
        fallbackRoughness = std::clamp(explicitOptics.roughness, 0.08f, 0.98f);
        stack.liveWetnessFraction = std::max(stack.liveWetnessFraction, std::clamp(explicitOptics.wetness, 0.0f, 1.0f));
        if (explicitOptics.snowIceCover >= 0.5f) {
            fallbackMatterClass = engine::surfaceExplorer::surfaceMatterClassSnowFirn;
        } else if (explicitOptics.exposedBedrockStrata >= 0.5f) {
            fallbackMatterClass = (explicitOptics.mineralGrainScale >= 0.5f)
                                      ? engine::surfaceExplorer::surfaceMatterClassMaficCrystalline
                                      : engine::surfaceExplorer::surfaceMatterClassSandstoneSedimentary;
        } else if (explicitOptics.mineralGrainScale < 0.15f) {
            fallbackMatterClass = engine::surfaceExplorer::surfaceMatterClassSandAeolian;
        } else {
            fallbackMatterClass = engine::surfaceExplorer::surfaceMatterClassIgneousGranite;
        }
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
    } else if (!fluidSample.hasFluid && !context.hasWater && cellSpacingMeters <= 32.0f &&
               regionalWeightsMayCarryTerrestrialChannelFluid(weights)) {
        const auto approximateTileEdge = static_cast<std::int32_t>(std::max(32.0f, cellSpacingMeters * 32.0f));
        fluidSample = evaluateTerrestrialArchetypeFluidFromCachedPoint(context.worldPositionMeters, context, weights,
                                                                       0.25, approximateTileEdge,
                                                                       cachedPoint.valid ? &cachedPoint : nullptr);
    }

    const bool isOpaqueMeltFluid = fluidSample.fluidMeltFraction > opaqueMeltFractionThreshold;
    const bool hasConsolidatedSeaIce =
        !isOpaqueMeltFluid && context.hasWater &&
        std::max(fluidSample.surfaceIceCoverFraction, static_cast<float>(context.surfaceIceFraction)) >=
            engine::surfaceExplorer::surfaceConsolidatedSeaIceThreshold;
    const double resolvedFluidElevationMeters =
        (!isOpaqueMeltFluid && context.hasWater && std::isfinite(context.waterSurfaceReferenceElevationMeters))
            ? (hasConsolidatedSeaIce
                   ? (context.waterSurfaceReferenceElevationMeters + std::max(0.0, context.seaIceFreeboardDeltaMeters))
                   : context.waterSurfaceReferenceElevationMeters)
            : (std::isfinite(fluidSample.fluidSurfaceElevationMeters) ? fluidSample.fluidSurfaceElevationMeters
                                                                      : solidBedMeters);
    const double resolvedFluidDepthMeters = (!isOpaqueMeltFluid && context.hasWater && context.waterDepthMeters > 0.0)
                                                ? context.waterDepthMeters
                                                : std::max(0.0, fluidSample.fluidDepthMeters);
    const bool emitActiveFluidSurface =
        fluidSample.hasFluid && (!isOpaqueMeltFluid || resolvedFluidElevationMeters > solidBedMeters + 0.05);
    const bool isOpaqueFluid = emitActiveFluidSurface && (isOpaqueMeltFluid || hasConsolidatedSeaIce);
    const bool isTerrestrialFluid =
        !isOpaqueMeltFluid && !context.hasWater &&
        (emitActiveFluidSurface || (fluidSample.opticalAbsorptionRgb.r + fluidSample.opticalAbsorptionRgb.g +
                                    fluidSample.opticalAbsorptionRgb.b) > 1.0e-5f);

    float fluidDirectionEast = 1.0f;
    float fluidDirectionSouth = 0.0f;
    float oceanWaveHeightMeters = 0.0f;
    float oceanWavePeriodSeconds = 0.0f;
    float fluidCoolingOrAeration = 0.0f;
    glm::vec3 fluidOpticalAbsorption = pureLiquidWaterOpticalAbsorptionRgb;
    float fluidFlowSpeed = std::max(0.0f, fluidSample.flowVelocityMetersPerSecond);
    float fluidTemperatureKelvin =
        fluidSample.fluidTemperatureKelvin > 1.0f ? fluidSample.fluidTemperatureKelvin : stack.surfaceTemperatureKelvin;
    double storedFluidSurfaceElevationMeters =
        context.hasNearbyWaterSurface && std::isfinite(context.waterSurfaceReferenceElevationMeters)
            ? context.waterSurfaceReferenceElevationMeters
            : solidBedMeters;

    if (emitActiveFluidSurface) {
        storedFluidSurfaceElevationMeters = resolvedFluidElevationMeters;
        fluidOpticalAbsorption = fluidSample.opticalAbsorptionRgb;
        if (!isOpaqueMeltFluid && context.hasWater) {
            oceanWaveHeightMeters = std::max(0.0f, context.oceanSignificantWaveHeightMeters) *
                                    std::clamp(context.liveWaveExposureFraction, 0.0f, 1.0f);
            oceanWavePeriodSeconds = std::max(0.0f, context.oceanPeakWavePeriodSeconds);
            fluidCoolingOrAeration = std::clamp(context.liveBreakingFoamFraction, 0.0f, 1.0f);
            projectWorldDirectionToChart(glm::dvec3{context.oceanDominantWaveDirectionUnit.coordinateX,
                                                    context.oceanDominantWaveDirectionUnit.coordinateY,
                                                    context.oceanDominantWaveDirectionUnit.coordinateZ},
                                         explorer, fluidDirectionEast, fluidDirectionSouth);
        } else if (isOpaqueMeltFluid) {
            fluidCoolingOrAeration = std::clamp(fluidSample.coolingCrustSkinFraction, 0.0f, 1.0f);
        } else {
            fluidCoolingOrAeration = std::clamp(fluidSample.aerationFraction, 0.0f, 1.0f);
            projectWorldDirectionToChart(glm::dvec3{fluidSample.flowDirectionWorldUnit.x,
                                                    fluidSample.flowDirectionWorldUnit.y,
                                                    fluidSample.flowDirectionWorldUnit.z},
                                         explorer, fluidDirectionEast, fluidDirectionSouth);
        }
    } else if (isTerrestrialFluid && std::isfinite(fluidSample.fluidSurfaceElevationMeters)) {
        storedFluidSurfaceElevationMeters = std::min(fluidSample.fluidSurfaceElevationMeters, solidBedMeters);
        fluidOpticalAbsorption = fluidSample.opticalAbsorptionRgb;
        fluidCoolingOrAeration = std::clamp(fluidSample.aerationFraction, 0.0f, 1.0f);
        projectWorldDirectionToChart(glm::dvec3{fluidSample.flowDirectionWorldUnit.x,
                                                fluidSample.flowDirectionWorldUnit.y,
                                                fluidSample.flowDirectionWorldUnit.z},
                                     explorer, fluidDirectionEast, fluidDirectionSouth);
    }

    // Translucent water is optically transparent to sunlight and must never be baked as an opaque horizon-shadow
    // occluder above submerged seabeds; only opaque fluid surfaces (molten crust / consolidated ice) raise the lid.
    const float clipmapSurfaceElevationMeters =
        isOpaqueFluid ? static_cast<float>(std::max(solidBedMeters, resolvedFluidElevationMeters))
                      : static_cast<float>(solidBedMeters);
    const float clipmapSkinTemperatureKelvin =
        std::max(stack.surfaceTemperatureKelvin, emitActiveFluidSurface ? fluidTemperatureKelvin : 0.0f);

    std::uint32_t columnFlags = 0U;
    if (context.hasWater || context.hasNearbyWaterSurface || (emitActiveFluidSurface && !isOpaqueMeltFluid)) {
        columnFlags |= sparseSdfColumnFlagHasWater;
    }
    if (isMolten) {
        columnFlags |= sparseSdfColumnFlagMoltenPlate;
    }
    if (hasConsolidatedSeaIce) {
        columnFlags |= sparseSdfColumnFlagConsolidatedSeaIce;
    }
    if (context.hasLiveDepositedMaterialOverride) {
        columnFlags |= sparseSdfColumnFlagLiveDepositedOverride;
    }
    if (emitActiveFluidSurface) {
        columnFlags |= sparseSdfColumnFlagHasActiveFluidSurface;
    }
    if (isOpaqueFluid) {
        columnFlags |= sparseSdfColumnFlagIsOpaqueFluid;
    }
    if (isTerrestrialFluid) {
        columnFlags |= sparseSdfColumnFlagIsTerrestrialFluid;
    }
    if (clipmapSkinTemperatureKelvin >= clipmapThermalEmissionThresholdKelvin) {
        columnFlags |= sparseSdfColumnFlagHasHighEmission;
    }

    const float fluidIceCover =
        emitActiveFluidSurface
            ? std::clamp(std::max(fluidSample.surfaceIceCoverFraction, static_cast<float>(context.surfaceIceFraction)),
                         0.0f, 1.0f)
            : 0.0f;
    const float stackWeight = (!skipBandARecipeAndStratigraphy && resolvedRecipe.active)
                                  ? std::clamp(resolvedRecipe.activeWeight, 0.0f, 1.0f)
                                  : 0.0f;
    const std::uint32_t packedFluidChannels =
        packUnorm8x4FluidChannels(emitActiveFluidSurface ? fluidSample.fluidMeltFraction : 0.0f, fluidIceCover,
                                  fluidCoolingOrAeration, emitActiveFluidSurface ? 1.0f : 0.0f);
    output.cell = GpuColumnContextCell{
        .elevationAndWater = {static_cast<float>(solidBedMeters), static_cast<float>(stack.baseMacroElevationMeters),
                              static_cast<float>(storedFluidSurfaceElevationMeters), stack.localSlopeGradient},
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
        .fluidOpticsAndVelocity = {fluidOpticalAbsorption.x, fluidOpticalAbsorption.y, fluidOpticalAbsorption.z,
                                   fluidFlowSpeed},
        .fluidWaveAndFlow = {oceanWaveHeightMeters, oceanWavePeriodSeconds, fluidDirectionEast, fluidDirectionSouth},
        .fluidWetness = stack.localSurfaceFluidWetness,
        .waterDepthMeters = emitActiveFluidSurface ? static_cast<float>(resolvedFluidDepthMeters) : 0.0f,
        .strataPhasePrimary = static_cast<float>(stack.strataPhasePrimary),
        .fluidTemperatureKelvin = fluidTemperatureKelvin,
        .packedFluidChannels = packedFluidChannels,
        .packedMetadata = (static_cast<std::uint32_t>(fallbackMatterClass & 0x0FU) << 20U) | (columnFlags << 24U),
        .clipmapSurfaceElevationMeters = clipmapSurfaceElevationMeters,
        .clipmapSkinTemperatureKelvin = clipmapSkinTemperatureKelvin,
    };

    if (baselineFluidOut != nullptr) {
        *baselineFluidOut = BaselineColumnFluidState{
            .solidBedElevationMeters = static_cast<float>(solidBedMeters),
            .baseMacroElevationMeters = static_cast<float>(stack.baseMacroElevationMeters),
            .fluidSurfaceElevationMeters = static_cast<float>(storedFluidSurfaceElevationMeters),
            .waterDepthMeters = emitActiveFluidSurface ? static_cast<float>(resolvedFluidDepthMeters) : 0.0f,
            .surfaceTemperatureKelvin = stack.surfaceTemperatureKelvin,
            .fluidTemperatureKelvin = fluidTemperatureKelvin,
            .oceanSignificantWaveHeightMeters = std::max(0.0f, context.oceanSignificantWaveHeightMeters),
            .oceanPeakWavePeriodSeconds = oceanWavePeriodSeconds,
            .fluidDirectionEast = fluidDirectionEast,
            .fluidDirectionSouth = fluidDirectionSouth,
            .fluidFlowVelocityMetersPerSecond = fluidFlowSpeed,
            .surfaceIceFraction = static_cast<float>(std::clamp(context.surfaceIceFraction, 0.0, 1.0)),
            .seaIceFreeboardDeltaMeters = static_cast<float>(std::max(0.0, context.seaIceFreeboardDeltaMeters)),
            .surfaceLiquidFraction = static_cast<float>(std::clamp(context.surfaceLiquidFraction, 0.0, 1.0)),
            .crustalTotalThicknessMeters = static_cast<float>(std::max(0.0, context.crustalTotalThicknessMeters)),
            .liveWaveExposureFraction = std::clamp(context.liveWaveExposureFraction, 0.0f, 1.0f),
            .liveBreakingFoamFraction = std::clamp(context.liveBreakingFoamFraction, 0.0f, 1.0f),
            .fluidWetness = stack.localSurfaceFluidWetness,
            .packedFluidChannels = packedFluidChannels,
            .baseColumnFlags = columnFlags,
            .clipmapSurfaceElevationMeters = clipmapSurfaceElevationMeters,
            .clipmapSkinTemperatureKelvin = clipmapSkinTemperatureKelvin,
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

    const float slopeGate = std::clamp((stack.localSlopeGradient - 0.20f) / 0.55f, 0.0f, 1.0f);
    if (!skipBandARecipeAndStratigraphy && resolvedRecipe.active && stackWeight > 1.0e-3f) {
        const float mantleDeposit = static_cast<float>(std::max(
            {0.0, output.recipe.talusDepositThicknessMeters, output.recipe.soilMantleCapThicknessMeters,
             output.recipe.snowAccumulationThicknessMeters,
             output.recipe.cryosphereIceMantleThicknessMeters * static_cast<double>(stack.localCryosphereIceMask)}));
        const float protrusion = static_cast<float>(std::max(0.0, output.recipe.hardLedgeProtrusionMeters) +
                                                    std::max(0.0, output.recipe.precipitateTerraceLipOverhangMeters)) *
                                 slopeGate;
        const float recess = static_cast<float>(std::max(0.0, output.recipe.softLayerRecessDepthMeters) +
                                                std::max(0.0, output.recipe.fractureApertureMeters)) *
                             slopeGate;
        const float archAllowance =
            (output.recipe.basalArchApertureHeightMeters > 0.5 && slopeGate > 0.15f)
                ? static_cast<float>(std::min(output.recipe.basalArchApertureHeightMeters, 12.0)) * slopeGate
                : 0.0f;
        output.upwardMarginMeters = std::clamp(std::max(mantleDeposit, protrusion) + 1.75f, 1.75f, 14.0f);
        output.downwardMarginMeters = std::clamp(recess + archAllowance + 1.75f, 1.75f, 18.0f);
    } else {
        output.upwardMarginMeters = 1.75f;
        output.downwardMarginMeters = 1.75f;
    }
    return output;
}

bool updateColumnContextCellFluidOnly(GpuColumnContextCell& cellInOut, const BaselineColumnFluidState& baseline,
                                      double eastMeters, double southMeters,
                                      const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                      double planetRadiusMeters,
                                      const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* localFlow) noexcept {
    using namespace engine::surfaceExplorer;
    using namespace engine::terrainArchetypes;
    if (!baseline.valid) {
        return false;
    }

    const float previousSolidBed = cellInOut.elevationAndWater.x;
    const float previousClipmapSurface = cellInOut.clipmapSurfaceElevationMeters;
    const float previousClipmapSkin = cellInOut.clipmapSkinTemperatureKelvin;
    const std::uint32_t preservedLowMetadata = cellInOut.packedMetadata & 0x00FFFFFFU;

    const auto restoreBaseline = [&]() noexcept {
        cellInOut.elevationAndWater.x = baseline.solidBedElevationMeters;
        cellInOut.elevationAndWater.y = baseline.baseMacroElevationMeters;
        cellInOut.elevationAndWater.z = baseline.fluidSurfaceElevationMeters;
        cellInOut.tectonicAndClimate.z = baseline.surfaceTemperatureKelvin;
        cellInOut.fluidOpticsAndVelocity.w = baseline.fluidFlowVelocityMetersPerSecond;
        cellInOut.fluidWaveAndFlow.x =
            baseline.oceanSignificantWaveHeightMeters * std::clamp(baseline.liveWaveExposureFraction, 0.0f, 1.0f);
        cellInOut.fluidWaveAndFlow.y = baseline.oceanPeakWavePeriodSeconds;
        cellInOut.fluidWaveAndFlow.z = baseline.fluidDirectionEast;
        cellInOut.fluidWaveAndFlow.w = baseline.fluidDirectionSouth;
        cellInOut.fluidWetness = baseline.fluidWetness;
        cellInOut.waterDepthMeters = baseline.waterDepthMeters;
        cellInOut.fluidTemperatureKelvin = baseline.fluidTemperatureKelvin;
        cellInOut.packedFluidChannels = baseline.packedFluidChannels;
        cellInOut.packedMetadata = preservedLowMetadata | (baseline.baseColumnFlags << 24U);
        cellInOut.clipmapSurfaceElevationMeters = baseline.clipmapSurfaceElevationMeters;
        cellInOut.clipmapSkinTemperatureKelvin = baseline.clipmapSkinTemperatureKelvin;
    };

    restoreBaseline();
    if (localFlow == nullptr || !hasValidLocalSurfaceFlowSnapshot(*localFlow)) {
        return std::abs(cellInOut.elevationAndWater.x - previousSolidBed) > 1.0e-3f ||
               std::abs(cellInOut.clipmapSurfaceElevationMeters - previousClipmapSurface) > 1.0e-3f ||
               std::abs(cellInOut.clipmapSkinTemperatureKelvin - previousClipmapSkin) > 1.0f;
    }

    float surfaceTemperatureKelvin = baseline.surfaceTemperatureKelvin;
    if (localFlow->useUniformAmbientShaderCooling) {
        surfaceTemperatureKelvin = evaluateAmbientQuiescentSkinTemperatureKelvin(*localFlow, surfaceTemperatureKelvin);
        cellInOut.tectonicAndClimate.z = surfaceTemperatureKelvin;
        cellInOut.fluidTemperatureKelvin =
            baseline.isMolten ? surfaceTemperatureKelvin : baseline.fluidTemperatureKelvin;
        cellInOut.clipmapSkinTemperatureKelvin = std::max(surfaceTemperatureKelvin, cellInOut.fluidTemperatureKelvin);
    }
    if (localFlow->ambientOnly) {
        return std::abs(cellInOut.elevationAndWater.x - previousSolidBed) > 1.0e-3f ||
               std::abs(cellInOut.clipmapSurfaceElevationMeters - previousClipmapSurface) > 1.0e-3f ||
               std::abs(cellInOut.clipmapSkinTemperatureKelvin - previousClipmapSkin) > 1.0f;
    }

    const core::Vector3Double unitDirection =
        chartToUnitDirection(explorer, planetRadiusMeters, eastMeters, southMeters);
    const glm::dvec3 surfaceDirectionUnit{unitDirection.coordinateX, unitDirection.coordinateY,
                                          unitDirection.coordinateZ};
    engine::surfaceExplorer::detail::LocalFlowBilinearCellStencil stencil{};
    if (!engine::surfaceExplorer::detail::resolveLocalFlowBilinearCellStencil(*localFlow, surfaceDirectionUnit,
                                                                              stencil)) {
        return std::abs(cellInOut.elevationAndWater.x - previousSolidBed) > 1.0e-3f ||
               std::abs(cellInOut.clipmapSurfaceElevationMeters - previousClipmapSurface) > 1.0e-3f ||
               std::abs(cellInOut.clipmapSkinTemperatureKelvin - previousClipmapSkin) > 1.0f;
    }

    const std::size_t stride = stencil.stride;
    double patchElevationMeters = 0.0;
    const BlendedShorelineOverlayAttributes blended =
        sampleLocalFlowGridAttributes(*localFlow, stencil.firstRowIndex * stride + stencil.firstColumnIndex,
                                      stencil.firstRowIndex * stride + stencil.secondColumnIndex,
                                      stencil.secondRowIndex * stride + stencil.firstColumnIndex,
                                      stencil.secondRowIndex * stride + stencil.secondColumnIndex, stencil.weightEast,
                                      stencil.weightSouth, patchElevationMeters);

    const double radialClearance = localFlow->halfExtentMeters - stencil.radialDistanceMeters;
    double radialBlendWeight = 1.0;
    if (localFlow->edgeBlendMarginMeters > 0.0 && radialClearance < localFlow->edgeBlendMarginMeters) {
        const double normalized = std::clamp(radialClearance / localFlow->edgeBlendMarginMeters, 0.0, 1.0);
        radialBlendWeight =
            normalized * normalized * normalized * (10.0 - 15.0 * normalized + 6.0 * normalized * normalized);
    }
    const double blendWeight = resolveLocalFlowOverlayBlendWeight(*localFlow, blended, radialBlendWeight);
    if (!(blendWeight > 0.0)) {
        return std::abs(cellInOut.elevationAndWater.x - previousSolidBed) > 1.0e-3f ||
               std::abs(cellInOut.clipmapSurfaceElevationMeters - previousClipmapSurface) > 1.0e-3f ||
               std::abs(cellInOut.clipmapSkinTemperatureKelvin - previousClipmapSkin) > 1.0f;
    }

    float waveExposure = baseline.liveWaveExposureFraction;
    if (localFlow->waveExposureFraction.size() >= stride * stride && std::isfinite(blended.waveExposureFraction)) {
        const float targetExposure = std::clamp(blended.waveExposureFraction, 0.0f, 1.0f);
        waveExposure =
            std::clamp(waveExposure + static_cast<float>(blendWeight) * (targetExposure - waveExposure), 0.0f, 1.0f);
    }
    float breakingFoam = baseline.liveBreakingFoamFraction;
    if (localFlow->breakingFoamFraction.size() >= stride * stride &&
        std::isfinite(blended.shallowWaterBreakingFoamFraction)) {
        const float targetFoam = std::clamp(blended.shallowWaterBreakingFoamFraction, 0.0f, 1.0f);
        breakingFoam =
            std::clamp(breakingFoam + static_cast<float>(blendWeight) * (targetFoam - breakingFoam), 0.0f, 1.0f);
    }
    const double velocityEast = static_cast<double>(resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
        blendWeight, blended.surfaceVelocityEastMetersPerSecond));
    const double velocitySouth = static_cast<double>(resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
        blendWeight, blended.surfaceVelocitySouthMetersPerSecond));
    const float flowSpeed = std::max(baseline.fluidFlowVelocityMetersPerSecond,
                                     static_cast<float>(std::hypot(velocityEast, velocitySouth)));

    std::uint32_t columnFlags =
        baseline.baseColumnFlags & ~(sparseSdfColumnFlagHasWater | sparseSdfColumnFlagConsolidatedSeaIce |
                                     sparseSdfColumnFlagHasActiveFluidSurface | sparseSdfColumnFlagIsOpaqueFluid |
                                     sparseSdfColumnFlagHasHighEmission);

    if (localFlow->fluidKind == SurfaceFlowFluidKind::Water) {
        const bool isDrainedWaterPatch =
            localFlow->mobileDepthMeters.size() >= stride * stride && !(blended.mobileDepthMeters > 0.0f);
        const double solidBed = static_cast<double>(baseline.solidBedElevationMeters);
        const double baseSurface =
            baseline.hasWater ? static_cast<double>(baseline.fluidSurfaceElevationMeters) : solidBed;
        const double effectivePatchElevation =
            isDrainedWaterPatch ? std::min(patchElevationMeters, baseSurface) : patchElevationMeters;
        const double blendedWaterElevation = baseSurface + blendWeight * (effectivePatchElevation - baseSurface);
        const double rawDynamicDepth = std::max(0.0, blendedWaterElevation - solidBed);
        const double effectiveDepth =
            baseline.hasWater
                ? rawDynamicDepth
                : std::min(static_cast<double>(std::max(0.0f, blended.mobileDepthMeters)), rawDynamicDepth);

        bool hasWater = baseline.hasWater;
        bool hasNearbyWater = baseline.hasNearbyWaterSurface;
        double waterDepth = baseline.waterDepthMeters;
        double fluidSurface = baseline.fluidSurfaceElevationMeters;
        float iceFraction = baseline.surfaceIceFraction;
        float freeboardDelta = baseline.seaIceFreeboardDeltaMeters;
        if (effectiveDepth > 1.0e-4) {
            hasWater = true;
            hasNearbyWater = true;
            waterDepth = effectiveDepth;
            fluidSurface = solidBed + effectiveDepth;
            if (blended.temperatureKelvin > 0.0f) {
                surfaceTemperatureKelvin =
                    surfaceTemperatureKelvin +
                    static_cast<float>(blendWeight) * (blended.temperatureKelvin - surfaceTemperatureKelvin);
            }
        } else if (hasWater && isDrainedWaterPatch) {
            hasWater = false;
            waterDepth = 0.0;
            iceFraction = 0.0f;
            freeboardDelta = 0.0f;
        }

        const bool emitFluid = hasWater && waterDepth >= liquidWaterMinimumDepthMeters;
        const bool hasConsolidatedIce = emitFluid && iceFraction >= surfaceConsolidatedSeaIceThreshold;
        const double storedFluidElevation = emitFluid
                                                ? (hasConsolidatedIce ? (fluidSurface + freeboardDelta) : fluidSurface)
                                                : (hasNearbyWater ? fluidSurface : solidBed);
        if (hasWater || hasNearbyWater || emitFluid) {
            columnFlags |= sparseSdfColumnFlagHasWater;
        }
        if (hasConsolidatedIce) {
            columnFlags |= sparseSdfColumnFlagConsolidatedSeaIce;
        }
        if (emitFluid) {
            columnFlags |= sparseSdfColumnFlagHasActiveFluidSurface;
            if (hasConsolidatedIce) {
                columnFlags |= sparseSdfColumnFlagIsOpaqueFluid;
            }
        }
        const float clipmapSurface = hasConsolidatedIce ? static_cast<float>(std::max(solidBed, storedFluidElevation))
                                                        : baseline.solidBedElevationMeters;
        const float clipmapSkin = std::max(surfaceTemperatureKelvin, emitFluid ? surfaceTemperatureKelvin : 0.0f);
        if (clipmapSkin >= clipmapThermalEmissionThresholdKelvin) {
            columnFlags |= sparseSdfColumnFlagHasHighEmission;
        }

        cellInOut.elevationAndWater.z = static_cast<float>(storedFluidElevation);
        cellInOut.tectonicAndClimate.z = surfaceTemperatureKelvin;
        cellInOut.fluidOpticsAndVelocity = {pureLiquidWaterOpticalAbsorptionRgb.x,
                                            pureLiquidWaterOpticalAbsorptionRgb.y,
                                            pureLiquidWaterOpticalAbsorptionRgb.z, flowSpeed};
        cellInOut.fluidWaveAndFlow.x = emitFluid ? (baseline.oceanSignificantWaveHeightMeters * waveExposure) : 0.0f;
        cellInOut.waterDepthMeters = emitFluid ? static_cast<float>(waterDepth) : 0.0f;
        cellInOut.fluidTemperatureKelvin = surfaceTemperatureKelvin;
        cellInOut.packedFluidChannels = packUnorm8x4FluidChannels(
            0.0f, emitFluid ? iceFraction : 0.0f, emitFluid ? breakingFoam : 0.0f, emitFluid ? 1.0f : 0.0f);
        cellInOut.packedMetadata = preservedLowMetadata | (columnFlags << 24U);
        cellInOut.clipmapSurfaceElevationMeters = clipmapSurface;
        cellInOut.clipmapSkinTemperatureKelvin = clipmapSkin;
        return std::abs(cellInOut.clipmapSurfaceElevationMeters - previousClipmapSurface) > 1.0e-3f;
    }

    // Active silicate melt / lava SWE patch update: shift macro & bed elevations by exact patch delta and refresh
    // bulk temperature, melt fraction, fluid depth, flow velocity, and opaque fluid emission channels in-place.
    const double baseMacro = static_cast<double>(baseline.baseMacroElevationMeters);
    const double updatedMacroElevation = baseMacro + blendWeight * (patchElevationMeters - baseMacro);
    const double elevationShift = updatedMacroElevation - baseMacro;
    const double updatedSolidBed = static_cast<double>(baseline.solidBedElevationMeters) + elevationShift;

    const float targetTemperatureKelvin =
        blended.bulkTemperatureKelvin > 0.0f ? blended.bulkTemperatureKelvin : blended.temperatureKelvin;
    if (targetTemperatureKelvin > 0.0f) {
        surfaceTemperatureKelvin = surfaceTemperatureKelvin + static_cast<float>(blendWeight) *
                                                                  (targetTemperatureKelvin - surfaceTemperatureKelvin);
    }
    double liquidFraction = static_cast<double>(baseline.surfaceLiquidFraction);
    if (localFlow->liquidMassFraction.size() >= stride * stride && std::isfinite(blended.liquidMassFraction)) {
        const double targetLiquid = std::clamp(static_cast<double>(blended.liquidMassFraction), 0.0, 1.0);
        liquidFraction = std::clamp(liquidFraction + blendWeight * (targetLiquid - liquidFraction), 0.0, 1.0);
    }

    const bool hasActiveMelt =
        baseline.isMolten && (liquidFraction > moltenSilicateMinimumLiquidFraction ||
                              static_cast<double>(surfaceTemperatureKelvin) >= silicateSolidusTemperatureKelvin);
    const double referenceCrustDepth =
        std::clamp(static_cast<double>(baseline.crustalTotalThicknessMeters), moltenMinimumCrustReferenceMeters,
                   moltenMaximumFluidDepthReferenceMeters);
    const double effectiveMeltFraction =
        hasActiveMelt ? std::clamp(std::max(liquidFraction,
                                            engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(
                                                silicateSolidusTemperatureKelvin, silicateLiquidusTemperatureKelvin,
                                                static_cast<double>(surfaceTemperatureKelvin))),
                                   0.0, 1.0)
                      : 0.0;
    const bool isOpaqueMelt = effectiveMeltFraction > static_cast<double>(opaqueMeltFractionThreshold);
    const bool emitMeltFluid = hasActiveMelt && (!isOpaqueMelt || updatedMacroElevation > updatedSolidBed + 0.05);
    const double meltDepth =
        emitMeltFluid ? std::max(moltenMinimumFluidDepthMeters, effectiveMeltFraction * referenceCrustDepth) : 0.0;
    const float coolingCrustSkin = static_cast<float>((baseline.packedFluidChannels >> 16U) & 0xFFU) * (1.0f / 255.0f);

    if (emitMeltFluid) {
        columnFlags |= sparseSdfColumnFlagHasActiveFluidSurface;
        if (isOpaqueMelt) {
            columnFlags |= sparseSdfColumnFlagIsOpaqueFluid;
        }
    }
    const float clipmapSurface = (emitMeltFluid && isOpaqueMelt)
                                     ? static_cast<float>(std::max(updatedSolidBed, updatedMacroElevation))
                                     : static_cast<float>(updatedSolidBed);
    if (surfaceTemperatureKelvin >= clipmapThermalEmissionThresholdKelvin) {
        columnFlags |= sparseSdfColumnFlagHasHighEmission;
    }

    cellInOut.elevationAndWater.x = static_cast<float>(updatedSolidBed);
    cellInOut.elevationAndWater.y = static_cast<float>(updatedMacroElevation);
    cellInOut.elevationAndWater.z = static_cast<float>(emitMeltFluid ? updatedMacroElevation : updatedSolidBed);
    cellInOut.tectonicAndClimate.z = surfaceTemperatureKelvin;
    cellInOut.fluidOpticsAndVelocity = {moltenSilicateOpticalAbsorptionRgb.x, moltenSilicateOpticalAbsorptionRgb.y,
                                        moltenSilicateOpticalAbsorptionRgb.z, flowSpeed};
    cellInOut.waterDepthMeters = static_cast<float>(meltDepth);
    cellInOut.fluidTemperatureKelvin = surfaceTemperatureKelvin;
    cellInOut.packedFluidChannels =
        packUnorm8x4FluidChannels(emitMeltFluid ? static_cast<float>(effectiveMeltFraction) : 0.0f, 0.0f,
                                  emitMeltFluid ? coolingCrustSkin : 0.0f, emitMeltFluid ? 1.0f : 0.0f);
    cellInOut.packedMetadata = preservedLowMetadata | (columnFlags << 24U);
    cellInOut.clipmapSurfaceElevationMeters = clipmapSurface;
    cellInOut.clipmapSkinTemperatureKelvin = surfaceTemperatureKelvin;
    return std::abs(cellInOut.elevationAndWater.x - previousSolidBed) > 1.0e-3f ||
           std::abs(cellInOut.clipmapSurfaceElevationMeters - previousClipmapSurface) > 1.0e-3f ||
           std::abs(cellInOut.clipmapSkinTemperatureKelvin - previousClipmapSkin) > 1.0f;
}

} // namespace derivean::render::sparseSdf
