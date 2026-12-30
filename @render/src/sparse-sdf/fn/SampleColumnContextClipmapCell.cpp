// Cohesive 2D ColumnContextClipmap cell sampler (372 lines): evaluates authoritative planetary relief, 5-pass
// GeologicalStackRecipe + 16-horizon stratigraphy, Band B macro optics, ocean/terrestrial/molten FluidChannel state,
// and SurfaceLightingClipmap elevation & thermal skin temperature in a single shared CPU pass per dirty clipmap cell.
#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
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
    engine::terrainArchetypes::DirectColumnTriangleCache& triangleCache) noexcept {
    using namespace engine::terrainArchetypes;
    constexpr ArchetypeDebugSettings solidSettings{.enableMicroLayer = false, .enableInstanceChannel = false};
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
        resolvedRecipe = resolveArchetypeGeologicalStackRecipe(weights.primaryIdentifier, context, weights);
    }

    EvaluatedColumnContextSample output{};
    output.horizons = prepareColumnHorizonProfile(context, stratigraphyState);
    PreparedGeologicalColumnStack stack = prepareGeologicalColumnStackWithHorizons(context, &output.horizons);
    if (cachedPoint.hasGeologicalFieldSample) {
        detail::applyGeologicalColumnMacroCoupling(cachedPoint.geologicalColumnMacroCoupling, stack);
    }
    output.recipe = resolvedRecipe.active ? resolvedRecipe.recipe : GeologicalStackRecipe{};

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
    if (hasValidPlanetary && output.horizons.horizonCount > 0U) {
        fallbackAlbedo = output.horizons.horizons[0U].linearAlbedoRgb;
        fallbackRoughness = output.horizons.horizons[0U].roughness;
        fallbackMatterClass = output.horizons.horizons[0U].matterClass;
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
    const float stackWeight = resolvedRecipe.active ? std::clamp(resolvedRecipe.activeWeight, 0.0f, 1.0f) : 0.0f;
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
        .packedFluidChannels =
            packUnorm8x4FluidChannels(emitActiveFluidSurface ? fluidSample.fluidMeltFraction : 0.0f, fluidIceCover,
                                      fluidCoolingOrAeration, emitActiveFluidSurface ? 1.0f : 0.0f),
        .packedMetadata = (static_cast<std::uint32_t>(fallbackMatterClass & 0x0FU) << 20U) | (columnFlags << 24U),
        .clipmapSurfaceElevationMeters = clipmapSurfaceElevationMeters,
        .clipmapSkinTemperatureKelvin = clipmapSkinTemperatureKelvin,
    };

    const float slopeGate = std::clamp((stack.localSlopeGradient - 0.20f) / 0.55f, 0.0f, 1.0f);
    if (resolvedRecipe.active && stackWeight > 1.0e-3f) {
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

} // namespace derivean::render::sparseSdf
