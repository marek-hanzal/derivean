// Cohesive CPU->GPU toroidal 2D ColumnContextClipmap updater (524 lines): evaluates dirty column strips in parallel
// via WorkQueue, deduplicates GeologicalStackRecipe and 16-horizon stratigraphy tables, refines finite-difference slope
// envelopes, and answers coarse surface height-envelope queries for pre-pass brick culling.
#include "sparse-sdf/fn/ColumnContextClipmapUpdater.hpp"

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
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
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <limits>
#include <mutex>

namespace derivean::render::sparseSdf {
namespace {

struct EvaluatedColumnSample {
    GpuColumnContextCell cell{};
    engine::terrainArchetypes::GeologicalStackRecipe recipe{};
    engine::terrainArchetypes::SharedColumnHorizonProfile horizons{};
    float upwardMarginMeters = 2.0f;
    float downwardMarginMeters = 2.0f;
};

[[nodiscard]] core::Vector3Double chartToUnitDirection(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                       double planetRadiusMeters, double eastMeters,
                                                       double southMeters) noexcept {
    const glm::dvec3 unit = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
    return {unit.x, unit.y, unit.z};
}

[[nodiscard]] EvaluatedColumnSample evaluateSingleClipmapColumn(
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

    EvaluatedColumnSample output{};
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

} // namespace

ColumnContextClipmapUpdater::ColumnContextClipmapUpdater() {
    ring0_ = {.gridSide = sparseSdfClipmapRing0Side,
              .bufferBaseCellOffset = 0U,
              .cellSpacingMeters = sparseSdfClipmapRing0CellSpacingMeters};
    ring1_ = {.gridSide = sparseSdfClipmapRing1Side,
              .bufferBaseCellOffset = sparseSdfClipmapRing0Side * sparseSdfClipmapRing0Side,
              .cellSpacingMeters = sparseSdfClipmapRing1CellSpacingMeters};
    cpuCells_.resize(sparseSdfClipmapTotalCellCount);
    cpuUpwardMarginsMeters_.assign(sparseSdfClipmapTotalCellCount, 2.0f);
    cpuDownwardMarginsMeters_.assign(sparseSdfClipmapTotalCellCount, 2.0f);
    reset();
}

void ColumnContextClipmapUpdater::reset() noexcept {
    ring0_.initialized = ring1_.initialized = false;
    ring0_.originCellX = ring0_.originCellZ = ring1_.originCellX = ring1_.originCellZ = 0;
    cpuRecipes_.clear();
    gpuRecipes_.clear();
    cpuStratigraphyProfiles_.clear();
    gpuStratigraphyRecords_.clear();
    liveModificationDeltas_.clear();
    cpuRecipes_.push_back(engine::terrainArchetypes::GeologicalStackRecipe{});
    gpuRecipes_.push_back(packGpuGeologicalStackRecipe(cpuRecipes_.front()));
    cpuStratigraphyProfiles_.push_back(engine::terrainArchetypes::SharedColumnHorizonProfile{});
    gpuStratigraphyRecords_.push_back(packGpuColumnStratigraphyRecord(cpuStratigraphyProfiles_.front()));
    lastDirtyCellCount_ = 0U;
}

void ColumnContextClipmapUpdater::updateForObserver(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                    const engine::surfaceExplorer::SurfaceRelief& relief,
                                                    double planetRadiusMeters, core::WorkQueue* workQueue,
                                                    bool forceFullRefresh,
                                                    std::vector<DirtyClipmapBufferSpan>& dirtySpansOut,
                                                    bool& tablesChangedOut, bool& liveDeltasChangedOut) {
    dirtySpansOut.clear();
    tablesChangedOut = liveDeltasChangedOut = false;
    lastDirtyCellCount_ = 0U;
    if (forceFullRefresh) {
        reset();
        tablesChangedOut = true;
    }
    const auto computeRingOrigin = [&](const ToroidalClipmapRingState& ring) noexcept {
        const auto halfSide = static_cast<std::int32_t>(ring.gridSide / 2U);
        const auto centerCellX = static_cast<std::int32_t>(std::floor(explorer.chartMeters.x / ring.cellSpacingMeters));
        const auto centerCellZ = static_cast<std::int32_t>(std::floor(explorer.chartMeters.y / ring.cellSpacingMeters));
        return std::pair<std::int32_t, std::int32_t>{centerCellX - halfSide, centerCellZ - halfSide};
    };
    const auto [target0X, target0Z] = computeRingOrigin(ring0_);
    const auto [target1X, target1Z] = computeRingOrigin(ring1_);
    evaluateRingDirtyCells(ring0_, target0X, target0Z, forceFullRefresh || !ring0_.initialized, explorer, relief,
                           planetRadiusMeters, workQueue, dirtySpansOut, tablesChangedOut);
    evaluateRingDirtyCells(ring1_, target1X, target1Z, forceFullRefresh || !ring1_.initialized, explorer, relief,
                           planetRadiusMeters, workQueue, dirtySpansOut, tablesChangedOut);
    rebuildLiveModificationDeltas(explorer, relief, planetRadiusMeters, liveDeltasChangedOut);
}

void ColumnContextClipmapUpdater::evaluateRingDirtyCells(ToroidalClipmapRingState& ring, std::int32_t targetOriginX,
                                                         std::int32_t targetOriginZ, bool fullRebuild,
                                                         const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                         const engine::surfaceExplorer::SurfaceRelief& relief,
                                                         double planetRadiusMeters, core::WorkQueue* workQueue,
                                                         std::vector<DirtyClipmapBufferSpan>& dirtySpansOut,
                                                         bool& tablesChangedOut) {
    const std::uint32_t side = ring.gridSide;
    const std::uint32_t mask = side - 1U;
    const std::int32_t deltaX = targetOriginX - ring.originCellX;
    const std::int32_t deltaZ = targetOriginZ - ring.originCellZ;
    if (!fullRebuild && deltaX == 0 && deltaZ == 0) {
        return;
    }
    const bool rebuildAll = fullRebuild || std::abs(deltaX) >= static_cast<std::int32_t>(side) ||
                            std::abs(deltaZ) >= static_cast<std::int32_t>(side);
    const std::int32_t previousOriginX = ring.originCellX;
    const std::int32_t previousOriginZ = ring.originCellZ;
    ring.originCellX = targetOriginX;
    ring.originCellZ = targetOriginZ;
    ring.initialized = true;

    struct DirtyCoordinate {
        std::int32_t cellX = 0;
        std::int32_t cellZ = 0;
        std::uint32_t storageIndex = 0U;
    };

    std::vector<DirtyCoordinate> dirtyCoordinates;
    dirtyCoordinates.reserve(rebuildAll ? static_cast<std::size_t>(side) * side
                                        : static_cast<std::size_t>(side) * (std::abs(deltaX) + std::abs(deltaZ) + 2U));
    std::vector<std::uint8_t> dirtyRows(side, 0U);
    for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
        const std::int32_t worldZ = targetOriginZ + static_cast<std::int32_t>(localZ);
        const bool rowOld =
            !rebuildAll && worldZ >= previousOriginZ && worldZ < previousOriginZ + static_cast<std::int32_t>(side);
        const std::uint32_t wrapZ = static_cast<std::uint32_t>(worldZ) & mask;
        for (std::uint32_t localX = 0U; localX < side; ++localX) {
            const std::int32_t worldX = targetOriginX + static_cast<std::int32_t>(localX);
            if (rowOld && worldX >= previousOriginX && worldX < previousOriginX + static_cast<std::int32_t>(side)) {
                continue;
            }
            const std::uint32_t wrapX = static_cast<std::uint32_t>(worldX) & mask;
            dirtyCoordinates.push_back({worldX, worldZ, ring.bufferBaseCellOffset + wrapZ * side + wrapX});
            dirtyRows[wrapZ] = 1U;
        }
    }
    if (dirtyCoordinates.empty()) {
        return;
    }

    const bool hasValidPlanetary =
        relief.planetaryCells && engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells);
    const auto* stratigraphyState = (hasValidPlanetary && relief.planetaryCells->processFields.sourceColumns)
                                        ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
                                        : nullptr;
    std::vector<EvaluatedColumnSample> evaluated(dirtyCoordinates.size());
    const auto evaluateColumnTask = [&](std::size_t taskIndex) {
        thread_local engine::terrainArchetypes::DirectColumnTriangleCache localTriangleCache{};
        ++localTriangleCache.generation;
        std::uint32_t hint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        const auto& coordinate = dirtyCoordinates[taskIndex];
        evaluated[taskIndex] = evaluateSingleClipmapColumn(
            static_cast<double>(coordinate.cellX) * ring.cellSpacingMeters,
            static_cast<double>(coordinate.cellZ) * ring.cellSpacingMeters, ring.cellSpacingMeters, explorer, relief,
            planetRadiusMeters, hasValidPlanetary, stratigraphyState, hint, localTriangleCache);
    };
    if (workQueue != nullptr && dirtyCoordinates.size() >= 64U) {
        workQueue->runBatch(dirtyCoordinates.size(), evaluateColumnTask);
    } else {
        for (std::size_t index = 0U; index < dirtyCoordinates.size(); ++index) {
            evaluateColumnTask(index);
        }
    }

    const auto internRecipe = [&](const engine::terrainArchetypes::GeologicalStackRecipe& recipe) noexcept {
        for (std::uint32_t existingIndex = 0U; existingIndex < cpuRecipes_.size(); ++existingIndex) {
            if (cpuRecipes_[existingIndex] == recipe) {
                return existingIndex;
            }
        }
        if (cpuRecipes_.size() >= sparseSdfMaximumStackRecipes) {
            return 0U;
        }
        const auto newIndex = static_cast<std::uint32_t>(cpuRecipes_.size());
        cpuRecipes_.push_back(recipe);
        gpuRecipes_.push_back(packGpuGeologicalStackRecipe(recipe));
        tablesChangedOut = true;
        return newIndex;
    };
    const auto internProfile = [&](const engine::terrainArchetypes::SharedColumnHorizonProfile& profile) noexcept {
        for (std::uint32_t existingIndex = 0U; existingIndex < cpuStratigraphyProfiles_.size(); ++existingIndex) {
            if (cpuStratigraphyProfiles_[existingIndex] == profile) {
                return existingIndex;
            }
        }
        if (cpuStratigraphyProfiles_.size() >= sparseSdfMaximumStratigraphyRecords) {
            return 0U;
        }
        const auto newIndex = static_cast<std::uint32_t>(cpuStratigraphyProfiles_.size());
        cpuStratigraphyProfiles_.push_back(profile);
        gpuStratigraphyRecords_.push_back(packGpuColumnStratigraphyRecord(profile));
        tablesChangedOut = true;
        return newIndex;
    };

    for (std::size_t index = 0U; index < dirtyCoordinates.size(); ++index) {
        const std::uint32_t storageSlot = dirtyCoordinates[index].storageIndex;
        const std::uint32_t recipeIndex = internRecipe(evaluated[index].recipe) & 0x3FFU;
        const std::uint32_t stratigraphyIndex = internProfile(evaluated[index].horizons) & 0x3FFU;
        GpuColumnContextCell cell = evaluated[index].cell;
        const std::uint32_t existingUpperBits = cell.packedMetadata & 0xFFF00000U;
        cell.packedMetadata = existingUpperBits | recipeIndex | (stratigraphyIndex << 10U);
        cpuCells_[storageSlot] = cell;
        cpuUpwardMarginsMeters_[storageSlot] = evaluated[index].upwardMarginMeters;
        cpuDownwardMarginsMeters_[storageSlot] = evaluated[index].downwardMarginMeters;
    }

    // Refine localSlopeGradient from central differences in LOGICAL grid coordinates (clamped at ring boundaries so
    // finite differences NEVER wrap across opposite sides of a 64 m / 384 m toroidal ring!).
    for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
        const std::uint32_t wrapZ =
            static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(localZ)) & mask;
        if (dirtyRows[wrapZ] == 0U) {
            continue;
        }
        const std::uint32_t previousLocalZ = localZ > 0U ? (localZ - 1U) : 0U;
        const std::uint32_t nextLocalZ = (localZ + 1U < side) ? (localZ + 1U) : (side - 1U);
        const float spanZ = static_cast<float>(nextLocalZ - previousLocalZ) * ring.cellSpacingMeters;
        const std::uint32_t wrappedPreviousZ =
            static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(previousLocalZ)) & mask;
        const std::uint32_t wrappedNextZ =
            static_cast<std::uint32_t>(targetOriginZ + static_cast<std::int32_t>(nextLocalZ)) & mask;
        for (std::uint32_t localX = 0U; localX < side; ++localX) {
            const std::uint32_t wrapX =
                static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(localX)) & mask;
            const std::uint32_t previousLocalX = localX > 0U ? (localX - 1U) : 0U;
            const std::uint32_t nextLocalX = (localX + 1U < side) ? (localX + 1U) : (side - 1U);
            const float spanX = static_cast<float>(nextLocalX - previousLocalX) * ring.cellSpacingMeters;
            const std::uint32_t wrappedPreviousX =
                static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(previousLocalX)) & mask;
            const std::uint32_t wrappedNextX =
                static_cast<std::uint32_t>(targetOriginX + static_cast<std::int32_t>(nextLocalX)) & mask;
            const float elevationWest =
                cpuCells_[ring.bufferBaseCellOffset + wrapZ * side + wrappedPreviousX].elevationAndWater.x;
            const float elevationEast =
                cpuCells_[ring.bufferBaseCellOffset + wrapZ * side + wrappedNextX].elevationAndWater.x;
            const float elevationNorth =
                cpuCells_[ring.bufferBaseCellOffset + wrappedPreviousZ * side + wrapX].elevationAndWater.x;
            const float elevationSouth =
                cpuCells_[ring.bufferBaseCellOffset + wrappedNextZ * side + wrapX].elevationAndWater.x;
            const float gradientMagnitude =
                std::hypot((elevationEast - elevationWest) / spanX, (elevationSouth - elevationNorth) / spanZ);
            const std::uint32_t slot = ring.bufferBaseCellOffset + wrapZ * side + wrapX;
            auto& centerSlope = cpuCells_[slot].elevationAndWater.w;
            centerSlope = std::max(centerSlope, gradientMagnitude);
            if (gradientMagnitude > 0.25f) {
                const float slopeBoost = std::clamp((gradientMagnitude - 0.25f) / 0.60f, 0.0f, 1.0f);
                cpuUpwardMarginsMeters_[slot] = std::max(cpuUpwardMarginsMeters_[slot], 2.0f + 4.5f * slopeBoost);
                cpuDownwardMarginsMeters_[slot] = std::max(cpuDownwardMarginsMeters_[slot], 2.0f + 7.5f * slopeBoost);
            }
        }
    }

    // Coalesce dirty toroidal rows into compact contiguous upload spans.
    std::uint32_t spanStartRow = side;
    for (std::uint32_t row = 0U; row <= side; ++row) {
        const bool isDirty = row < side && dirtyRows[row] != 0U;
        if (isDirty && spanStartRow == side) {
            spanStartRow = row;
        } else if (!isDirty && spanStartRow < side) {
            dirtySpansOut.push_back(DirtyClipmapBufferSpan{
                .firstCellIndex = ring.bufferBaseCellOffset + spanStartRow * side,
                .cellCount = (row - spanStartRow) * side,
            });
            spanStartRow = side;
        }
    }
    lastDirtyCellCount_ += static_cast<std::uint32_t>(dirtyCoordinates.size());
}

void ColumnContextClipmapUpdater::rebuildLiveModificationDeltas(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, bool& liveDeltasChangedOut) {
    // 2.5D live bolide craters, seismic edits, and deposited voxels are already baked authoritatively into
    // solidBedElevationMeters and fallbackOptics by sampleWorldArchetypeContextFromPlanetaryReliefDirect; this table
    // remains reserved for additive 3D-only subterranean/overhang live modifications without double-carving craters.
    static_cast<void>(explorer);
    static_cast<void>(relief);
    static_cast<void>(planetRadiusMeters);
    liveDeltasChangedOut = false;
}

void ColumnContextClipmapUpdater::queryElevationEnvelopeMeters(float eastMinMeters, float eastMaxMeters,
                                                               float southMinMeters, float southMaxMeters,
                                                               float& minimumElevationMetersOut,
                                                               float& maximumElevationMetersOut,
                                                               float& upwardMarginMetersOut,
                                                               float& downwardMarginMetersOut) const noexcept {
    const auto queryRing = [&](const ToroidalClipmapRingState& ring, bool allowBoundaryClamp) noexcept -> bool {
        if (!ring.initialized) {
            return false;
        }
        const float minCellX = eastMinMeters / ring.cellSpacingMeters - static_cast<float>(ring.originCellX);
        const float maxCellX = eastMaxMeters / ring.cellSpacingMeters - static_cast<float>(ring.originCellX);
        const float minCellZ = southMinMeters / ring.cellSpacingMeters - static_cast<float>(ring.originCellZ);
        const float maxCellZ = southMaxMeters / ring.cellSpacingMeters - static_cast<float>(ring.originCellZ);
        const float maxValidIndex = static_cast<float>(ring.gridSide - 1U);
        if (!allowBoundaryClamp &&
            (minCellX < 0.0f || minCellZ < 0.0f || maxCellX >= maxValidIndex || maxCellZ >= maxValidIndex)) {
            return false;
        }
        const std::int32_t minimumGridX = std::clamp<std::int32_t>(static_cast<std::int32_t>(std::floor(minCellX)) - 1,
                                                                   0, static_cast<std::int32_t>(ring.gridSide - 1U));
        const std::int32_t maximumGridX = std::clamp<std::int32_t>(static_cast<std::int32_t>(std::ceil(maxCellX)) + 1,
                                                                   0, static_cast<std::int32_t>(ring.gridSide - 1U));
        const std::int32_t minimumGridZ = std::clamp<std::int32_t>(static_cast<std::int32_t>(std::floor(minCellZ)) - 1,
                                                                   0, static_cast<std::int32_t>(ring.gridSide - 1U));
        const std::int32_t maximumGridZ = std::clamp<std::int32_t>(static_cast<std::int32_t>(std::ceil(maxCellZ)) + 1,
                                                                   0, static_cast<std::int32_t>(ring.gridSide - 1U));
        const std::uint32_t mask = ring.gridSide - 1U;
        float minimumElevation = std::numeric_limits<float>::infinity();
        float maximumElevation = -std::numeric_limits<float>::infinity();
        float maximumUpward = 1.75f;
        float maximumDownward = 1.75f;
        for (std::int32_t gridIndexZ = minimumGridZ; gridIndexZ <= maximumGridZ; ++gridIndexZ) {
            const std::uint32_t wrapZ = static_cast<std::uint32_t>(ring.originCellZ + gridIndexZ) & mask;
            const std::uint32_t rowBase = ring.bufferBaseCellOffset + wrapZ * ring.gridSide;
            for (std::int32_t gridIndexX = minimumGridX; gridIndexX <= maximumGridX; ++gridIndexX) {
                const std::uint32_t wrapX = static_cast<std::uint32_t>(ring.originCellX + gridIndexX) & mask;
                const std::uint32_t slot = rowBase + wrapX;
                const float columnElevation = cpuCells_[slot].elevationAndWater.x;
                minimumElevation = std::min(minimumElevation, columnElevation);
                maximumElevation = std::max(maximumElevation, columnElevation);
                maximumUpward = std::max(maximumUpward, cpuUpwardMarginsMeters_[slot]);
                maximumDownward = std::max(maximumDownward, cpuDownwardMarginsMeters_[slot]);
            }
        }
        minimumElevationMetersOut = minimumElevation;
        maximumElevationMetersOut = maximumElevation;
        upwardMarginMetersOut = maximumUpward;
        downwardMarginMetersOut = maximumDownward;
        return std::isfinite(minimumElevation) && std::isfinite(maximumElevation);
    };
    if (!queryRing(ring0_, false) && !queryRing(ring1_, true)) {
        minimumElevationMetersOut = -1000.0f;
        maximumElevationMetersOut = 1000.0f;
        upwardMarginMetersOut = 12.0f;
        downwardMarginMetersOut = 12.0f;
    }
}

float ColumnContextClipmapUpdater::sampleCenterSurfaceElevationMeters(float chartEastMeters,
                                                                      float chartSouthMeters) const noexcept {
    float minimumElevation = 0.0f;
    float maximumElevation = 0.0f;
    float unusedUpward = 0.0f;
    float unusedDownward = 0.0f;
    queryElevationEnvelopeMeters(chartEastMeters, chartEastMeters, chartSouthMeters, chartSouthMeters, minimumElevation,
                                 maximumElevation, unusedUpward, unusedDownward);
    return 0.5f * (minimumElevation + maximumElevation);
}

} // namespace derivean::render::sparseSdf
