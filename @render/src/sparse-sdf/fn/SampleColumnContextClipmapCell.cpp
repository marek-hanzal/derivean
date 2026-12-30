#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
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

[[nodiscard]] core::Vector3Double chartToUnitDirection(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                       double planetRadiusMeters, double eastMeters,
                                                       double southMeters) noexcept {
    const glm::dvec3 unit = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
    return {unit.x, unit.y, unit.z};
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
    const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context, solidSettings, false);

    ArchetypeCachedPointSample cachedPoint{};
    const ArchetypeLandCornerElevationSample elevationSample = evaluateArchetypeLandCornerElevationSample(
        context.unitDirection, context, weights, 1.0, static_cast<double>(cellSpacingMeters), &cachedPoint, nullptr,
        stratigraphyState, false);
    const double solidBedMeters =
        elevationSample.valid ? elevationSample.solidBedElevationMeters : context.solidSeabedElevationMeters;
    const ResolvedGeologicalStackRecipe resolvedRecipe =
        resolveArchetypeGeologicalStackRecipe(weights.primaryIdentifier, context, weights);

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
    std::uint8_t fallbackMatterClass = engine::surfaceExplorer::surfaceMatterClassIgneousGranite;
    if (output.horizons.horizonCount > 0U) {
        fallbackAlbedo = output.horizons.horizons[0U].linearAlbedoRgb;
        fallbackRoughness = output.horizons.horizons[0U].roughness;
        fallbackMatterClass = output.horizons.horizons[0U].matterClass;
    }
    const bool isMolten = !weights.isFallback && weights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean;
    if (isMolten) {
        fallbackAlbedo = chilledSilicateCrustAlbedoRgb;
        fallbackRoughness = chilledSilicateCrustRoughness;
        fallbackMatterClass = engine::surfaceExplorer::surfaceMatterClassMoltenSilicateCrust;
    } else if (!weights.isFallback && weights.primaryIdentifier != ArchetypeIdentifier::LiquidWaterOcean &&
               cachedPoint.valid) {
        // Populate fallbackOptics from the exact same macro 2.5D constituent evaluator Band B CDLOD uses so the
        // 100..138 m Band A <-> Band B optical transition is completely seamless!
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
    }

    std::uint32_t columnFlags = 0U;
    if (context.hasWater || context.hasNearbyWaterSurface) {
        columnFlags |= sparseSdfColumnFlagHasWater;
    }
    if (isMolten) {
        columnFlags |= sparseSdfColumnFlagMoltenPlate;
    }
    if (context.surfaceIceFraction >= engine::surfaceExplorer::surfaceConsolidatedSeaIceThreshold) {
        columnFlags |= sparseSdfColumnFlagConsolidatedSeaIce;
    }
    if (context.hasLiveDepositedMaterialOverride) {
        columnFlags |= sparseSdfColumnFlagLiveDepositedOverride;
    }

    const float stackWeight = resolvedRecipe.active ? std::clamp(resolvedRecipe.activeWeight, 0.0f, 1.0f) : 0.0f;
    output.cell = GpuColumnContextCell{
        .elevationAndWater = {static_cast<float>(solidBedMeters), static_cast<float>(stack.baseMacroElevationMeters),
                              static_cast<float>(context.waterSurfaceReferenceElevationMeters),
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
        .fluidWetness = stack.localSurfaceFluidWetness,
        .waterDepthMeters = static_cast<float>(std::max(0.0, context.waterDepthMeters)),
        .strataPhasePrimary = static_cast<float>(stack.strataPhasePrimary),
        .packedMetadata = (static_cast<std::uint32_t>(fallbackMatterClass & 0x0FU) << 20U) | (columnFlags << 24U),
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
