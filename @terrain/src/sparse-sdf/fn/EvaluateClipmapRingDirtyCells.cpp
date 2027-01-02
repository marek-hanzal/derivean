// Cohesive clipmap dirty-cell evaluator (400 lines): evaluates dirty ring cells in parallel via core::WorkQueue,
// interns deduplicated geological recipes/stratigraphy tables using hot/cold split scratch arrays, updates
// margins/counters, and emits GPU upload spans.
#include "sparse-sdf/fn/EvaluateClipmapRingDirtyCells.hpp"

#include "branchless-math/fn/BranchlessBitMath.hpp"
#include "branchless-math/fn/CompilerAssumptions.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/ColumnContextSpatialEnvelopeHelpers.hpp"
#include "sparse-sdf/fn/ColumnContextSubcellElevation.hpp"
#include "sparse-sdf/fn/EmitDirtyClipmapSpans.hpp"
#include "sparse-sdf/fn/InternColumnContextTables.hpp"
#include "sparse-sdf/fn/PackSparseSdfGpuSchemas.hpp"
#include "sparse-sdf/fn/RefineColumnContextClipmapSlope.hpp"
#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/fn/TiledLayout2D.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::terrain::sparseSdf::detail {
namespace {

constexpr float localFlowMaximumRingSpacingMeters = 32.0f;

[[nodiscard]] bool applyFluidOnlyPatchAndSyncEnvelope(
    ColumnContextClipmapState& clipmapState, std::span<ColumnContextSpatialEnvelopeTile> ringEnvelopeTiles,
    const DirtyClipmapCoordinate& coordinate, float cellSpacingMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeLocalFlowOverlay) noexcept {
    const float previousSolidElevation = clipmapState.cpuCells[coordinate.storageIndex].elevationAndWater.x;
    bool solidShift = updateColumnContextCellFluidOnly(clipmapState.cpuCells[coordinate.storageIndex],
                                                       clipmapState.baselineFluidCells[coordinate.storageIndex],
                                                       static_cast<double>(coordinate.cellX) * cellSpacingMeters,
                                                       static_cast<double>(coordinate.cellZ) * cellSpacingMeters,
                                                       explorer, planetRadiusMeters, activeLocalFlowOverlay);
    const float updatedSolidElevation = clipmapState.cpuCells[coordinate.storageIndex].elevationAndWater.x;
    if (updatedSolidElevation != previousSolidElevation) {
        const std::uint32_t tileIndex = coordinate.mortonStorageIndex >> spatialLayout::tiledGrid2DCellsPerTileShift;
        const std::uint32_t intraCell = coordinate.mortonStorageIndex & spatialLayout::tiledGrid2DIntraTileCellMask;
        ringEnvelopeTiles[tileIndex].surfaceElevationsMeters[intraCell] = updatedSolidElevation;
        solidShift = true;
    }
    return solidShift;
}

} // namespace

void evaluateRingDirtyCells(ColumnContextClipmapState& clipmapState, std::uint32_t ringIndex,
                            std::int32_t targetOriginX, std::int32_t targetOriginZ, bool fullRebuild,
                            bool ringWasUninitialized,
                            const std::array<ClipmapDirtyChartRectangle, 2U>& dirtyRectangles,
                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                            const engine::surfaceExplorer::SurfaceRelief& relief,
                            const engine::surfaceExplorer::SurfaceRelief& reliefWithoutLocalFlow,
                            const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeLocalFlowOverlay,
                            double planetRadiusMeters, core::WorkQueue* workQueue,
                            std::vector<DirtyClipmapBufferSpan>& dirtySpansOut, bool& tablesChangedOut) {
    ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
    const std::uint32_t side = ring.gridSide;
    if (side < spatialLayout::tiledGrid2DTileDimension || !std::has_single_bit(side)) {
        return;
    }
    engine::branchlessMath::assumePowerOfTwoUint32(side);
    engine::branchlessMath::assumeCondition(side >= spatialLayout::tiledGrid2DTileDimension);
    const std::uint32_t mask = side - 1U;
    const std::int32_t deltaX = targetOriginX - ring.originCellX;
    const std::int32_t deltaZ = targetOriginZ - ring.originCellZ;
    const bool checkLocalFlowRectangles = (ring.cellSpacingMeters <= localFlowMaximumRingSpacingMeters) &&
                                          (dirtyRectangles[0U].valid || dirtyRectangles[1U].valid);
    if (!fullRebuild && deltaX == 0 && deltaZ == 0 && !checkLocalFlowRectangles) {
        return;
    }
    const bool rebuildAll = fullRebuild || ring.hasPreservedOriginChartMeters ||
                            std::abs(deltaX) >= static_cast<std::int32_t>(side) ||
                            std::abs(deltaZ) >= static_cast<std::int32_t>(side);
    const std::int32_t previousOriginX = ring.originCellX;
    const std::int32_t previousOriginZ = ring.originCellZ;
    ring.originCellX = targetOriginX;
    ring.originCellZ = targetOriginZ;
    ring.preservedOriginEastMeters = 0.0f;
    ring.preservedOriginSouthMeters = 0.0f;
    ring.hasPreservedOriginChartMeters = false;
    ring.initialized = true;

    auto& dirtyCoordinates = clipmapState.scratchDirtyCoordinates;
    dirtyCoordinates.clear();
    clipmapState.scratchDirtyRowColumnMasks.fill({0ULL, 0ULL});
    clipmapState.scratchSlopeRowColumnMasks.fill({0ULL, 0ULL});

    const bool hasValidPlanetary =
        relief.planetaryCells && engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells);
    const bool hasBaselineStorage = hasValidPlanetary && ringIndex < sparseSdfLocalFlowBaselineRingCount &&
                                    clipmapState.baselineFluidCells.size() >= sparseSdfLocalFlowBaselineCellCount;
    bool hasAnyFullCellWork = false;
    bool hasAnyFluidOnlyWork = false;

    for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
        const std::int32_t worldZ = targetOriginZ + static_cast<std::int32_t>(localZ);
        const bool rowOld =
            !rebuildAll && worldZ >= previousOriginZ && worldZ < previousOriginZ + static_cast<std::int32_t>(side);
        const std::uint32_t wrapZ = static_cast<std::uint32_t>(worldZ) & mask;
        const std::uint32_t mortonTileZBits =
            static_cast<std::uint32_t>(spatialLayout::morton2DDilatedNibbleTable[wrapZ >> 3U]) << 1U;
        const std::uint32_t intraTileRowOffset = (wrapZ & 7U) << 3U;
        for (std::uint32_t localX = 0U; localX < side; ++localX) {
            const std::int32_t worldX = targetOriginX + static_cast<std::int32_t>(localX);
            const bool insideOldRing =
                rowOld && worldX >= previousOriginX && worldX < previousOriginX + static_cast<std::int32_t>(side);
            if (insideOldRing &&
                (!checkLocalFlowRectangles ||
                 !isCellInsideDirtyRectangles(worldX, worldZ, ring.cellSpacingMeters, dirtyRectangles))) {
                continue;
            }
            const std::uint32_t wrapX = static_cast<std::uint32_t>(worldX) & mask;
            const std::uint32_t storageSlot = ring.bufferBaseCellOffset + wrapZ * side + wrapX;
            const std::uint32_t mortonTileIndex =
                mortonTileZBits | spatialLayout::morton2DDilatedNibbleTable[wrapX >> 3U];
            const std::uint32_t mortonStorageSlot =
                (mortonTileIndex << spatialLayout::tiledGrid2DCellsPerTileShift) | intraTileRowOffset | (wrapX & 7U);
            const bool fluidOnlyPatch =
                insideOldRing && hasBaselineStorage && clipmapState.baselineFluidCells[storageSlot].valid;
            dirtyCoordinates.push_back(DirtyClipmapCoordinate{
                .cellX = worldX,
                .cellZ = worldZ,
                .storageIndex = storageSlot,
                .mortonStorageIndex = mortonStorageSlot,
                .fluidOnlyPatch = fluidOnlyPatch,
            });
            const std::uint64_t columnBit = 1ULL << (wrapX & 63U);
            clipmapState.scratchDirtyRowColumnMasks[wrapZ][wrapX >> 6U] |= columnBit;
            clipmapState.scratchSlopeRowColumnMasks[wrapZ][wrapX >> 6U] =
                engine::branchlessMath::conditionalBitOrUint64(
                    clipmapState.scratchSlopeRowColumnMasks[wrapZ][wrapX >> 6U], !fluidOnlyPatch, columnBit);
            hasAnyFullCellWork |= !fluidOnlyPatch;
            hasAnyFluidOnlyWork |= fluidOnlyPatch;
        }
    }
    if (dirtyCoordinates.empty()) {
        return;
    }

    const auto* stratigraphyState = (hasValidPlanetary && relief.planetaryCells->processFields.sourceColumns)
                                        ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
                                        : nullptr;
    // Skip per-column recipe/stratigraphy interning on planetary-horizon rings (>= 2048 m spacing, beyond 24.6 km)
    // so thousands of distant Voronoi columns never saturate the 512-slot epoch table needed by Rings 0..6.
    const bool skipBandARecipeAndStratigraphy = ring.cellSpacingMeters >= 2048.0f;
    const bool useSeparateBaselineRelief = hasBaselineStorage && activeLocalFlowOverlay != nullptr;
    const engine::surfaceExplorer::SurfaceRelief& samplingRelief =
        useSeparateBaselineRelief ? reliefWithoutLocalFlow : relief;

    const std::span<ColumnContextSpatialEnvelopeTile> ringEnvelopeTiles{
        clipmapState.mortonEnvelopeTiles.data() + computeColumnContextEnvelopeRingTileOffset(ringIndex),
        sparseSdfClipmapEnvelopeTilesPerRing};
    bool solidMutatedInFluidOnlyPatch = false;
    if (!hasAnyFullCellWork) {
        std::atomic<bool> anySolidShift{false};
        constexpr std::size_t fluidCellsPerBatch = 128U;
        const std::size_t batchCount = (dirtyCoordinates.size() + fluidCellsPerBatch - 1U) / fluidCellsPerBatch;
        const auto runFluidBatch = [&](std::size_t batchIndex) {
            bool localSolidShift = false;
            const std::size_t startIndex = batchIndex * fluidCellsPerBatch;
            const std::size_t endIndex = std::min(startIndex + fluidCellsPerBatch, dirtyCoordinates.size());
            for (std::size_t index = startIndex; index < endIndex; ++index) {
                localSolidShift |= applyFluidOnlyPatchAndSyncEnvelope(
                    clipmapState, ringEnvelopeTiles, dirtyCoordinates[index], ring.cellSpacingMeters, explorer,
                    planetRadiusMeters, activeLocalFlowOverlay);
            }
            if (localSolidShift) {
                anySolidShift.store(true, std::memory_order_relaxed);
            }
        };
        if (workQueue != nullptr && batchCount >= 2U) {
            workQueue->runBatch(batchCount, runFluidBatch);
        } else {
            for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
                runFluidBatch(batchIndex);
            }
        }
        solidMutatedInFluidOnlyPatch = anySolidShift.load(std::memory_order_relaxed);
        if (solidMutatedInFluidOnlyPatch) {
            std::array<std::uint64_t, 4U> dirtyTileMasks{};
            for (const auto& coordinate : dirtyCoordinates) {
                markColumnContextEnvelopeTileDirty(dirtyTileMasks, coordinate.mortonStorageIndex >>
                                                                       spatialLayout::tiledGrid2DCellsPerTileShift);
            }
            refreshDirtyColumnContextEnvelopeTileSummaries(ringEnvelopeTiles, dirtyTileMasks);
        }
    } else {
        auto& evaluated = clipmapState.scratchEvaluatedSamples;
        evaluated.resize(dirtyCoordinates.size());
        auto& packedRecipes = clipmapState.scratchPackedRecipes;
        if (!skipBandARecipeAndStratigraphy) {
            packedRecipes.resize(dirtyCoordinates.size());
        }
        auto& fallbackRecords = clipmapState.scratchFallbackStratigraphyRecords;
        auto& fallbackHashes = clipmapState.scratchFallbackStratigraphyHashes;
        fallbackRecords.resize(dirtyCoordinates.size());
        fallbackHashes.resize(dirtyCoordinates.size());

        const bool evaluateSubcells =
            clipmapRingUsesSubcellElevation(ringIndex) &&
            clipmapState.ringSubcellRawElevations.size() >= sparseSdfSubcellElevationCellCount;
        const float effectiveElevationSpacingMeters = clipmapRingEffectiveElevationSpacingMeters(ringIndex);
        const std::uint32_t subcellRingStorageOffset =
            evaluateSubcells ? computeSubcellRingStorageOffset(ringIndex) : 0U;

        std::atomic<bool> anyFluidOnlySolidShift{false};
        const std::size_t cellsPerWorkerBatch = evaluateSubcells ? 16U : 64U;
        const std::size_t batchCount = (dirtyCoordinates.size() + cellsPerWorkerBatch - 1U) / cellsPerWorkerBatch;
        const auto evaluateColumnBatch = [&](std::size_t batchIndex) {
            thread_local engine::terrainArchetypes::DirectColumnTriangleCache localTriangleCache{};
            ++localTriangleCache.generation;
            std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
            const std::size_t startIndex = batchIndex * cellsPerWorkerBatch;
            const std::size_t endIndex = std::min(startIndex + cellsPerWorkerBatch, dirtyCoordinates.size());
            bool localSolidShift = false;
            for (std::size_t index = startIndex; index < endIndex; ++index) {
                const auto& coordinate = dirtyCoordinates[index];
                if (coordinate.fluidOnlyPatch) {
                    localSolidShift |= applyFluidOnlyPatchAndSyncEnvelope(clipmapState, ringEnvelopeTiles, coordinate,
                                                                          ring.cellSpacingMeters, explorer,
                                                                          planetRadiusMeters, activeLocalFlowOverlay);
                    continue;
                }
                const double eastMeters = static_cast<double>(coordinate.cellX) * ring.cellSpacingMeters;
                const double southMeters = static_cast<double>(coordinate.cellZ) * ring.cellSpacingMeters;
                BaselineColumnFluidState* baselineTarget =
                    hasBaselineStorage ? &clipmapState.baselineFluidCells[coordinate.storageIndex] : nullptr;
                SubcellSamplingContext subcellContext{};
                const EvaluatedColumnContextSample sampled = sampleColumnContextClipmapCell(
                    eastMeters, southMeters, ring.cellSpacingMeters, explorer, samplingRelief, planetRadiusMeters,
                    hasValidPlanetary, stratigraphyState, hint, localTriangleCache,
                    clipmapState.cachedVoronoiStratigraphyHot, skipBandARecipeAndStratigraphy, baselineTarget,
                    useSeparateBaselineRelief ? activeLocalFlowOverlay : nullptr, effectiveElevationSpacingMeters,
                    evaluateSubcells ? &subcellContext : nullptr);
                if (evaluateSubcells) {
                    const std::uint32_t localRingSlot = coordinate.storageIndex - ring.bufferBaseCellOffset;
                    const std::uint32_t subcellSlot = subcellRingStorageOffset + localRingSlot;
                    clipmapState.ringSubcellRawElevations[subcellSlot] = evaluateClipmapCellSubcellRawElevations(
                        eastMeters, southMeters, ring.cellSpacingMeters, effectiveElevationSpacingMeters, explorer,
                        planetRadiusMeters, stratigraphyState, subcellContext);
                }
                EvaluatedClipmapCellHotScratch& entry = evaluated[index];
                entry.cell = sampled.cell;
                entry.upwardMarginMeters = sampled.upwardMarginMeters;
                entry.downwardMarginMeters = sampled.downwardMarginMeters;
                entry.skipRecipeAndStratigraphy = sampled.skipRecipeAndStratigraphy;
                entry.hasActiveRecipe = sampled.hasActiveRecipe;
                entry.cachedStratigraphyColumnIndex = sampled.cachedStratigraphyColumnIndex;
                entry.fallbackStratigraphyIndex = -1;
                if (!sampled.skipRecipeAndStratigraphy) {
                    if (sampled.hasActiveRecipe) {
                        packedRecipes[index] = packGpuGeologicalStackRecipe(sampled.recipe);
                        entry.recipeHash = hashPackedGpuRecordBytes(packedRecipes[index]);
                    }
                    if (sampled.cachedStratigraphyColumnIndex < 0) {
                        fallbackRecords[index] = packQuantizedFallbackGpuColumnStratigraphyRecord(sampled.horizons);
                        fallbackHashes[index] = hashPackedGpuRecordBytes(fallbackRecords[index]);
                        entry.fallbackStratigraphyIndex = static_cast<std::int32_t>(index);
                    }
                }
            }
            if (localSolidShift) {
                anyFluidOnlySolidShift.store(true, std::memory_order_relaxed);
            }
        };
        if (workQueue != nullptr && batchCount >= 2U) {
            workQueue->runBatch(batchCount, evaluateColumnBatch);
        } else {
            for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
                evaluateColumnBatch(batchIndex);
            }
        }
        solidMutatedInFluidOnlyPatch = anyFluidOnlySolidShift.load(std::memory_order_relaxed);

        // Deterministic sequential interning preserves 1T == NT insertion order bit-for-bit.
        const std::uint32_t recipeEpochEndLimit =
            clipmapState.activeTableEpoch == 0U ? sparseSdfStackRecipesPerEpoch : sparseSdfMaximumStackRecipes;
        const std::uint32_t stratigraphyEpochEndLimit = clipmapState.activeTableEpoch == 0U
                                                            ? sparseSdfStratigraphyRecordsPerEpoch
                                                            : sparseSdfMaximumStratigraphyRecords;
        std::array<std::uint64_t, 4U> dirtyEnvelopeTileMasks{};
        bool hasPreviousInternedRecipe = false;
        std::uint64_t previousInternedRecipeHash = 0U;
        std::uint32_t previousInternedRecipeIndex = 0U;
        GpuGeologicalStackRecipe previousInternedPackedRecipe{};
        for (std::size_t index = 0U; index < dirtyCoordinates.size(); ++index) {
            if (dirtyCoordinates[index].fluidOnlyPatch) {
                if (solidMutatedInFluidOnlyPatch) {
                    markColumnContextEnvelopeTileDirty(dirtyEnvelopeTileMasks,
                                                       dirtyCoordinates[index].mortonStorageIndex >>
                                                           spatialLayout::tiledGrid2DCellsPerTileShift);
                }
                continue;
            }
            const std::uint32_t storageSlot = dirtyCoordinates[index].storageIndex;
            const EvaluatedClipmapCellHotScratch& entry = evaluated[index];
            std::uint32_t recipeIndex = 0U;
            std::uint32_t stratigraphyIndex = 0U;
            if (!entry.skipRecipeAndStratigraphy) {
                if (entry.hasActiveRecipe) {
                    const GpuGeologicalStackRecipe& candidatePackedRecipe = packedRecipes[index];
                    if (hasPreviousInternedRecipe && entry.recipeHash == previousInternedRecipeHash &&
                        arePackedGpuRecordBytesEqual(candidatePackedRecipe, previousInternedPackedRecipe)) {
                        recipeIndex = previousInternedRecipeIndex;
                    } else {
                        recipeIndex =
                            internPackedGpuRecord(clipmapState, clipmapState.gpuRecipes, clipmapState.recipeInternTable,
                                                  clipmapState.recipeEpochWriteCursor, recipeEpochEndLimit,
                                                  candidatePackedRecipe, entry.recipeHash, "GeologicalStackRecipe",
                                                  tablesChangedOut) &
                            0x3FFU;
                        hasPreviousInternedRecipe = true;
                        previousInternedRecipeHash = entry.recipeHash;
                        previousInternedRecipeIndex = recipeIndex;
                        previousInternedPackedRecipe = candidatePackedRecipe;
                    }
                }
                if (entry.cachedStratigraphyColumnIndex >= 0) {
                    const auto columnIndex = static_cast<std::size_t>(entry.cachedStratigraphyColumnIndex);
                    std::uint32_t& cachedSlotIndex = clipmapState.cachedColumnInternedStratigraphyIndex[columnIndex];
                    if (cachedSlotIndex == sparseSdfInternInvalidSlotIndex) {
                        ensureFallbackVoronoiColumnStratigraphy(clipmapState, columnIndex, samplingRelief,
                                                                planetRadiusMeters, stratigraphyState);
                        const CachedVoronoiColumnStratigraphyCold& cachedColdEntry =
                            clipmapState.cachedVoronoiStratigraphyCold[columnIndex];
                        cachedSlotIndex = internPackedGpuRecord(
                            clipmapState, clipmapState.gpuStratigraphyRecords, clipmapState.stratigraphyInternTable,
                            clipmapState.stratigraphyEpochWriteCursor, stratigraphyEpochEndLimit,
                            cachedColdEntry.packedRecord, cachedColdEntry.packedHash, "ColumnStratigraphyRecord",
                            tablesChangedOut);
                    }
                    stratigraphyIndex = cachedSlotIndex & 0x3FFU;
                } else if (entry.fallbackStratigraphyIndex >= 0) {
                    const auto fallbackSlot = static_cast<std::size_t>(entry.fallbackStratigraphyIndex);
                    stratigraphyIndex =
                        internPackedGpuRecord(clipmapState, clipmapState.gpuStratigraphyRecords,
                                              clipmapState.stratigraphyInternTable,
                                              clipmapState.stratigraphyEpochWriteCursor, stratigraphyEpochEndLimit,
                                              fallbackRecords[fallbackSlot], fallbackHashes[fallbackSlot],
                                              "ColumnStratigraphyRecord", tablesChangedOut) &
                        0x3FFU;
                }
            }
            GpuColumnContextCell cell = entry.cell;
            cell.packedMetadata = (cell.packedMetadata & 0xFFF00000U) | recipeIndex | (stratigraphyIndex << 10U);
            clipmapState.cpuCells[storageSlot] = cell;
            const std::uint32_t packedMortonIndex = dirtyCoordinates[index].mortonStorageIndex;
            const std::uint32_t tileIndex = packedMortonIndex >> spatialLayout::tiledGrid2DCellsPerTileShift;
            const std::uint32_t intraCell = packedMortonIndex & spatialLayout::tiledGrid2DIntraTileCellMask;
            ColumnContextSpatialEnvelopeTile& tile = ringEnvelopeTiles[tileIndex];
            tile.surfaceElevationsMeters[intraCell] = cell.elevationAndWater.x;
            tile.upwardMarginsMeters[intraCell] = entry.upwardMarginMeters;
            tile.downwardMarginsMeters[intraCell] = entry.downwardMarginMeters;
            markColumnContextEnvelopeTileDirty(dirtyEnvelopeTileMasks, tileIndex);
        }

        refreshDirtyColumnContextEnvelopeTileSummaries(ringEnvelopeTiles, dirtyEnvelopeTileMasks);
        if (evaluateSubcells) {
            packClipmapSubcellResidualsForDirtyRing(clipmapState, ringIndex, targetOriginX, targetOriginZ,
                                                    clipmapState.scratchSlopeRowColumnMasks,
                                                    clipmapState.scratchDirtyRowColumnMasks);
        }
        refineColumnContextRingSlopes(clipmapState, ring, targetOriginX, targetOriginZ,
                                      clipmapState.scratchSlopeRowColumnMasks, clipmapState.scratchDirtyRowColumnMasks);
    }

    refreshRingFluidAndEmissionCounts(clipmapState, ringIndex);
    emitDirtyRowSubSpans(ring.bufferBaseCellOffset, side, clipmapState.scratchDirtyRowColumnMasks, dirtySpansOut);
    clipmapState.lastDirtyCellCount += static_cast<std::uint32_t>(dirtyCoordinates.size());
    const std::uint32_t ringBit = 1U << ringIndex;
    clipmapState.lastDirtyRingMask |= ringBit;
    if (fullRebuild || ringWasUninitialized) {
        clipmapState.lastMutatedSolidRingMask |= ringBit;
        clipmapState.lastDirtyFluidRingMask |= ringBit;
    } else {
        if (deltaX != 0 || deltaZ != 0) {
            clipmapState.lastScrolledRingMask |= ringBit;
        }
        if (hasAnyFluidOnlyWork) {
            clipmapState.lastDirtyFluidRingMask |= ringBit;
            if (solidMutatedInFluidOnlyPatch) {
                clipmapState.lastMutatedSolidRingMask |= ringBit;
            }
        }
    }
}

} // namespace derivean::terrain::sparseSdf::detail
