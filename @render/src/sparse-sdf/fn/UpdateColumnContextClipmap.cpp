// Cohesive unified 7-ring toroidal ColumnContextClipmap updater (953 lines): maintains persistent Voronoi column
// stratigraphy caches, deterministic 64-bit open-addressed interning, persistent scratch buffers, zero-collapse
// staggered chart re-anchor & altitude-gated fine rings, zero-walk in-place local-flow fluid patching, and 2D sub-span
// dirty upload masks with split solid/fluid/scrolled ring tracking.
#include "sparse-sdf/fn/UpdateColumnContextClipmap.hpp"

#include "planet-columns/schema/PlanetColumns.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/PackSparseSdfGpuSchemas.hpp"
#include "sparse-sdf/fn/RefineColumnContextClipmapSlope.hpp"
#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::render::sparseSdf {
namespace {

constexpr float localFlowMaximumRingSpacingMeters = 32.0f;
constexpr double altitudeFreezeRingZeroMeters = 300.0;
constexpr double altitudeFreezeRingOneMeters = 1500.0;
constexpr std::uint32_t minimumAuthoritativeStratigraphyUnits = 3U;

template <typename PackedGpuRecord>
[[nodiscard]] std::uint64_t hashPackedGpuRecordBytes(const PackedGpuRecord& record) noexcept {
    static_assert(sizeof(PackedGpuRecord) % sizeof(std::uint64_t) == 0U);
    constexpr std::size_t wordCount = sizeof(PackedGpuRecord) / sizeof(std::uint64_t);
    std::array<std::uint64_t, wordCount> words{};
    std::memcpy(words.data(), &record, sizeof(PackedGpuRecord));
    std::uint64_t hash = 14695981039346656037ULL;
    for (const std::uint64_t word : words) {
        hash ^= word;
        hash *= 1099511628211ULL;
        hash ^= (hash >> 33U);
    }
    return hash != 0U ? hash : 1ULL;
}

template <typename PackedGpuRecord>
[[nodiscard]] bool arePackedGpuRecordBytesEqual(const PackedGpuRecord& firstRecord,
                                                const PackedGpuRecord& secondRecord) noexcept {
    static_assert(sizeof(PackedGpuRecord) % sizeof(std::uint64_t) == 0U);
    constexpr std::size_t wordCount = sizeof(PackedGpuRecord) / sizeof(std::uint64_t);
    std::array<std::uint64_t, wordCount> firstWords{};
    std::array<std::uint64_t, wordCount> secondWords{};
    std::memcpy(firstWords.data(), &firstRecord, sizeof(PackedGpuRecord));
    std::memcpy(secondWords.data(), &secondRecord, sizeof(PackedGpuRecord));
    return firstWords == secondWords;
}

template <typename PackedGpuRecord>
void seedDefaultInternHashSlot(std::array<OpenAddressedInternSlot, sparseSdfInternHashTableCapacity>& internTable,
                               const PackedGpuRecord& defaultRecord) noexcept {
    const std::uint64_t defaultHash = hashPackedGpuRecordBytes(defaultRecord);
    const std::uint32_t probeSlot = static_cast<std::uint32_t>(defaultHash) & sparseSdfInternHashTableMask;
    internTable[probeSlot] = OpenAddressedInternSlot{.hash = defaultHash, .entryIndex = 0U};
}

template <typename PackedGpuRecord>
[[nodiscard]] std::uint32_t internPackedGpuRecord(
    std::vector<PackedGpuRecord>& gpuRecords,
    std::array<OpenAddressedInternSlot, sparseSdfInternHashTableCapacity>& internTable,
    std::uint32_t& epochWriteCursorInOut, std::uint32_t epochEndLimit, const PackedGpuRecord& candidateRecord,
    std::uint64_t candidateHash, bool& tablesChangedOut) {
    std::uint32_t probeSlot = static_cast<std::uint32_t>(candidateHash) & sparseSdfInternHashTableMask;
    for (std::uint32_t probeCount = 0U; probeCount < sparseSdfInternHashTableCapacity; ++probeCount) {
        OpenAddressedInternSlot& slot = internTable[probeSlot];
        if (slot.entryIndex == sparseSdfInternInvalidSlotIndex) {
            if (epochWriteCursorInOut >= epochEndLimit) {
                return 0U;
            }
            const std::uint32_t newIndex = epochWriteCursorInOut++;
            if (newIndex < gpuRecords.size()) {
                gpuRecords[newIndex] = candidateRecord;
            } else {
                gpuRecords.push_back(candidateRecord);
            }
            slot = OpenAddressedInternSlot{.hash = candidateHash, .entryIndex = newIndex};
            tablesChangedOut = true;
            return newIndex;
        }
        if (slot.hash == candidateHash && arePackedGpuRecordBytesEqual(gpuRecords[slot.entryIndex], candidateRecord)) {
            return slot.entryIndex;
        }
        probeSlot = (probeSlot + 1U) & sparseSdfInternHashTableMask;
    }
    return 0U;
}

void flipInternTablesForPreservedReanchorEpoch(ColumnContextClipmapState& clipmapState) {
    clipmapState.activeTableEpoch ^= 1U;
    clipmapState.recipeInternTable.fill(OpenAddressedInternSlot{});
    clipmapState.stratigraphyInternTable.fill(OpenAddressedInternSlot{});
    std::fill(clipmapState.cachedColumnInternedStratigraphyIndex.begin(),
              clipmapState.cachedColumnInternedStratigraphyIndex.end(), sparseSdfInternInvalidSlotIndex);
    const GpuGeologicalStackRecipe defaultGpuRecipe =
        packGpuGeologicalStackRecipe(engine::terrainArchetypes::GeologicalStackRecipe{});
    const GpuColumnStratigraphyRecord defaultGpuStratigraphy =
        packGpuColumnStratigraphyRecord(engine::terrainArchetypes::SharedColumnHorizonProfile{});
    if (clipmapState.gpuRecipes.empty()) {
        clipmapState.gpuRecipes.push_back(defaultGpuRecipe);
    }
    if (clipmapState.gpuStratigraphyRecords.empty()) {
        clipmapState.gpuStratigraphyRecords.push_back(defaultGpuStratigraphy);
    }
    seedDefaultInternHashSlot(clipmapState.recipeInternTable, clipmapState.gpuRecipes[0U]);
    seedDefaultInternHashSlot(clipmapState.stratigraphyInternTable, clipmapState.gpuStratigraphyRecords[0U]);
    if (clipmapState.activeTableEpoch == 1U) {
        if (clipmapState.gpuRecipes.size() < sparseSdfStackRecipesPerEpoch) {
            clipmapState.gpuRecipes.resize(sparseSdfStackRecipesPerEpoch, defaultGpuRecipe);
        }
        if (clipmapState.gpuStratigraphyRecords.size() < sparseSdfStratigraphyRecordsPerEpoch) {
            clipmapState.gpuStratigraphyRecords.resize(sparseSdfStratigraphyRecordsPerEpoch, defaultGpuStratigraphy);
        }
        clipmapState.recipeEpochWriteCursor = sparseSdfStackRecipesPerEpoch;
        clipmapState.stratigraphyEpochWriteCursor = sparseSdfStratigraphyRecordsPerEpoch;
    } else {
        clipmapState.recipeEpochWriteCursor = 1U;
        clipmapState.stratigraphyEpochWriteCursor = 1U;
    }
}

void ensureCachedVoronoiColumnStratigraphy(
    ColumnContextClipmapState& clipmapState, const engine::surfaceExplorer::SurfaceRelief& relief,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState, bool hasValidPlanetary) {
    if (!hasValidPlanetary || stratigraphyState == nullptr || stratigraphyState->activeUnitCount.empty()) {
        clipmapState.cachedVoronoiStratigraphy.clear();
        clipmapState.cachedColumnInternedStratigraphyIndex.clear();
        clipmapState.cachedStratigraphyPlanetSeed = 0U;
        clipmapState.cachedStratigraphyBaseRevision = 0U;
        clipmapState.cachedStratigraphyStatePointer = nullptr;
        return;
    }
    const std::uint64_t planetSeed = relief.planetaryCells->planetSeed;
    if (clipmapState.cachedStratigraphyPlanetSeed == planetSeed &&
        clipmapState.cachedStratigraphyBaseRevision == relief.baseRevision &&
        clipmapState.cachedStratigraphyStatePointer == static_cast<const void*>(stratigraphyState) &&
        clipmapState.cachedVoronoiStratigraphy.size() == stratigraphyState->activeUnitCount.size()) {
        return;
    }

    const std::size_t columnCount = stratigraphyState->activeUnitCount.size();
    clipmapState.cachedVoronoiStratigraphy.assign(columnCount, CachedVoronoiColumnStratigraphy{});
    clipmapState.cachedColumnInternedStratigraphyIndex.assign(columnCount, sparseSdfInternInvalidSlotIndex);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (stratigraphyState->activeUnitCount[columnIndex] < minimumAuthoritativeStratigraphyUnits) {
            continue;
        }
        engine::terrainArchetypes::WorldArchetypeContext columnKeyContext{};
        columnKeyContext.columnIndex = columnIndex;
        auto& entry = clipmapState.cachedVoronoiStratigraphy[columnIndex];
        entry.horizons = engine::terrainArchetypes::prepareColumnHorizonProfile(columnKeyContext, stratigraphyState);
        if (entry.horizons.horizonCount > 0U) {
            entry.packedRecord = packGpuColumnStratigraphyRecord(entry.horizons);
            entry.packedHash = hashPackedGpuRecordBytes(entry.packedRecord);
            entry.valid = true;
        }
    }
    clipmapState.cachedStratigraphyPlanetSeed = planetSeed;
    clipmapState.cachedStratigraphyBaseRevision = relief.baseRevision;
    clipmapState.cachedStratigraphyStatePointer = static_cast<const void*>(stratigraphyState);
}

[[nodiscard]] ClipmapDirtyChartRectangle computeLocalFlowDirtyChartRectangle(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters) noexcept {
    if (!relief.localFlow || !engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) ||
        relief.localFlow->ambientOnly) {
        return {};
    }
    const auto& localFlow = *relief.localFlow;
    const double upwardDot = glm::dot(localFlow.centerDirectionUnit, explorer.up);
    if (upwardDot <= 0.05) {
        return {};
    }
    const double safeRadius = std::max(planetRadiusMeters, 1.0);
    const double centerEastMeters = (glm::dot(localFlow.centerDirectionUnit, explorer.east) * safeRadius) / upwardDot;
    const double centerSouthMeters = (glm::dot(localFlow.centerDirectionUnit, explorer.south) * safeRadius) / upwardDot;
    const double paddedHalfSpan =
        std::max(localFlow.halfExtentMeters, 0.0) + 2.0 * std::max(localFlow.cellSpacingMeters, 1.0);
    return ClipmapDirtyChartRectangle{
        .minimumChartX = centerEastMeters - paddedHalfSpan,
        .maximumChartX = centerEastMeters + paddedHalfSpan,
        .minimumChartZ = centerSouthMeters - paddedHalfSpan,
        .maximumChartZ = centerSouthMeters + paddedHalfSpan,
        .valid = true,
    };
}

[[nodiscard]] bool isCellInsideDirtyRectangles(
    std::int32_t worldX, std::int32_t worldZ, float cellSpacingMeters,
    const std::array<ClipmapDirtyChartRectangle, 2U>& dirtyRectangles) noexcept {
    const double coordinateX = static_cast<double>(worldX) * static_cast<double>(cellSpacingMeters);
    const double coordinateZ = static_cast<double>(worldZ) * static_cast<double>(cellSpacingMeters);
    const double cellMargin = 0.5 * static_cast<double>(cellSpacingMeters);
    for (const auto& rectangle : dirtyRectangles) {
        if (rectangle.valid && coordinateX >= rectangle.minimumChartX - cellMargin &&
            coordinateX <= rectangle.maximumChartX + cellMargin &&
            coordinateZ >= rectangle.minimumChartZ - cellMargin &&
            coordinateZ <= rectangle.maximumChartZ + cellMargin) {
            return true;
        }
    }
    return false;
}

void emitDirtyRowSubSpans(std::uint32_t ringBaseCellOffset, std::uint32_t side,
                          std::span<const std::array<std::uint64_t, 2U>> rowColumnMasks,
                          std::vector<DirtyClipmapBufferSpan>& dirtySpansOut) {
    constexpr std::uint64_t fullMaskWord = ~0ULL;
    std::uint32_t fullRowRunStart = side;
    const auto flushFullRows = [&](std::uint32_t endRow) {
        if (fullRowRunStart < side) {
            dirtySpansOut.push_back(DirtyClipmapBufferSpan{
                .firstCellIndex = ringBaseCellOffset + fullRowRunStart * side,
                .cellCount = (endRow - fullRowRunStart) * side,
            });
            fullRowRunStart = side;
        }
    };

    for (std::uint32_t row = 0U; row < side; ++row) {
        const std::uint64_t lowWord = rowColumnMasks[row][0U];
        const std::uint64_t highWord = rowColumnMasks[row][1U];
        if (lowWord == fullMaskWord && highWord == fullMaskWord) {
            if (fullRowRunStart == side) {
                fullRowRunStart = row;
            }
            continue;
        }
        flushFullRows(row);
        if ((lowWord | highWord) == 0ULL) {
            continue;
        }
        const std::uint32_t rowBaseCell = ringBaseCellOffset + row * side;
        std::uint32_t column = 0U;
        while (column < side) {
            const std::uint64_t activeWord = (column < 64U) ? (lowWord >> column) : (highWord >> (column - 64U));
            if (activeWord == 0ULL) {
                column = (column < 64U) ? 64U : side;
                continue;
            }
            const auto skipZeros = static_cast<std::uint32_t>(std::countr_zero(activeWord));
            column += skipZeros;
            if (column >= side) {
                break;
            }
            const std::uint32_t spanStart = column;
            while (column < side) {
                const std::uint64_t runWord = (column < 64U) ? (lowWord >> column) : (highWord >> (column - 64U));
                if (runWord == 0ULL) {
                    break;
                }
                const auto onesCount = static_cast<std::uint32_t>(std::countr_one(runWord));
                if (onesCount == 0U) {
                    break;
                }
                const std::uint32_t remainingInWord = (column < 64U) ? (64U - column) : (side - column);
                column += std::min(onesCount, remainingInWord);
            }
            dirtySpansOut.push_back(DirtyClipmapBufferSpan{
                .firstCellIndex = rowBaseCell + spanStart,
                .cellCount = column - spanStart,
            });
        }
    }
    flushFullRows(side);
}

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
    const bool allowFluidOnlyOverlay = hasValidPlanetary;
    const bool hasBaselineStorage = allowFluidOnlyOverlay && ringIndex < sparseSdfLocalFlowBaselineRingCount &&
                                    clipmapState.baselineFluidCells.size() >= sparseSdfLocalFlowBaselineCellCount;
    bool hasAnyFullCellWork = false;
    bool hasAnyFluidOnlyWork = false;

    for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
        const std::int32_t worldZ = targetOriginZ + static_cast<std::int32_t>(localZ);
        const bool rowOld =
            !rebuildAll && worldZ >= previousOriginZ && worldZ < previousOriginZ + static_cast<std::int32_t>(side);
        const std::uint32_t wrapZ = static_cast<std::uint32_t>(worldZ) & mask;
        for (std::uint32_t localX = 0U; localX < side; ++localX) {
            const std::int32_t worldX = targetOriginX + static_cast<std::int32_t>(localX);
            const bool insideOldRing =
                rowOld && worldX >= previousOriginX && worldX < previousOriginX + static_cast<std::int32_t>(side);
            if (insideOldRing) {
                if (!checkLocalFlowRectangles ||
                    !isCellInsideDirtyRectangles(worldX, worldZ, ring.cellSpacingMeters, dirtyRectangles)) {
                    continue;
                }
            }
            const std::uint32_t wrapX = static_cast<std::uint32_t>(worldX) & mask;
            const std::uint32_t storageSlot = ring.bufferBaseCellOffset + wrapZ * side + wrapX;
            const bool fluidOnlyPatch =
                insideOldRing && hasBaselineStorage && clipmapState.baselineFluidCells[storageSlot].valid;
            dirtyCoordinates.push_back(DirtyClipmapCoordinate{
                .cellX = worldX,
                .cellZ = worldZ,
                .storageIndex = storageSlot,
                .fluidOnlyPatch = fluidOnlyPatch,
            });
            const std::uint64_t columnBit = 1ULL << (wrapX & 63U);
            clipmapState.scratchDirtyRowColumnMasks[wrapZ][wrapX >> 6U] |= columnBit;
            if (!fluidOnlyPatch) {
                clipmapState.scratchSlopeRowColumnMasks[wrapZ][wrapX >> 6U] |= columnBit;
                hasAnyFullCellWork = true;
            } else {
                hasAnyFluidOnlyWork = true;
            }
        }
    }
    if (dirtyCoordinates.empty()) {
        return;
    }

    const auto* stratigraphyState = (hasValidPlanetary && relief.planetaryCells->processFields.sourceColumns)
                                        ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
                                        : nullptr;
    // Band B/C GPU meshlets resolve VolumeStack optics across Rings 0..6, so keep cached stratigraphy & stack recipes
    // populated on outer rings (O(1) via pre-cached Voronoi column stratigraphy + open-addressed hash interning).
    constexpr bool skipBandARecipeAndStratigraphy = false;
    const bool useSeparateBaselineRelief = hasBaselineStorage && activeLocalFlowOverlay != nullptr;
    const engine::surfaceExplorer::SurfaceRelief& samplingRelief =
        useSeparateBaselineRelief ? reliefWithoutLocalFlow : relief;

    bool solidMutatedInFluidOnlyPatch = false;
    if (!hasAnyFullCellWork) {
        // Pure local-flow fluid-only patch on resident cells: zero Delaunay walks, zero archetype evaluation!
        std::atomic<bool> anySolidShift{false};
        constexpr std::size_t fluidCellsPerBatch = 128U;
        const std::size_t batchCount = (dirtyCoordinates.size() + fluidCellsPerBatch - 1U) / fluidCellsPerBatch;
        const auto runFluidBatch = [&](std::size_t batchIndex) {
            bool localSolidShift = false;
            const std::size_t startIndex = batchIndex * fluidCellsPerBatch;
            const std::size_t endIndex = std::min(startIndex + fluidCellsPerBatch, dirtyCoordinates.size());
            for (std::size_t index = startIndex; index < endIndex; ++index) {
                const auto& coordinate = dirtyCoordinates[index];
                const bool shifted =
                    updateColumnContextCellFluidOnly(clipmapState.cpuCells[coordinate.storageIndex],
                                                     clipmapState.baselineFluidCells[coordinate.storageIndex],
                                                     static_cast<double>(coordinate.cellX) * ring.cellSpacingMeters,
                                                     static_cast<double>(coordinate.cellZ) * ring.cellSpacingMeters,
                                                     explorer, planetRadiusMeters, activeLocalFlowOverlay);
                localSolidShift |= shifted;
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
    } else {
        auto& evaluated = clipmapState.scratchEvaluatedSamples;
        evaluated.resize(dirtyCoordinates.size());
        auto& fallbackRecords = clipmapState.scratchFallbackStratigraphyRecords;
        auto& fallbackHashes = clipmapState.scratchFallbackStratigraphyHashes;
        fallbackRecords.resize(dirtyCoordinates.size());
        fallbackHashes.resize(dirtyCoordinates.size());

        std::atomic<bool> anyFluidOnlySolidShift{false};
        constexpr std::size_t cellsPerWorkerBatch = 64U;
        const std::size_t batchCount = (dirtyCoordinates.size() + cellsPerWorkerBatch - 1U) / cellsPerWorkerBatch;
        const auto evaluateColumnBatch = [&](std::size_t batchIndex) {
            thread_local engine::terrainArchetypes::DirectColumnTriangleCache localTriangleCache{};
            ++localTriangleCache.generation;
            std::uint32_t hint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
            const std::size_t startIndex = batchIndex * cellsPerWorkerBatch;
            const std::size_t endIndex = std::min(startIndex + cellsPerWorkerBatch, dirtyCoordinates.size());
            bool localSolidShift = false;
            for (std::size_t index = startIndex; index < endIndex; ++index) {
                const auto& coordinate = dirtyCoordinates[index];
                if (coordinate.fluidOnlyPatch) {
                    const bool shifted =
                        updateColumnContextCellFluidOnly(clipmapState.cpuCells[coordinate.storageIndex],
                                                         clipmapState.baselineFluidCells[coordinate.storageIndex],
                                                         static_cast<double>(coordinate.cellX) * ring.cellSpacingMeters,
                                                         static_cast<double>(coordinate.cellZ) * ring.cellSpacingMeters,
                                                         explorer, planetRadiusMeters, activeLocalFlowOverlay);
                    localSolidShift |= shifted;
                    continue;
                }
                BaselineColumnFluidState* baselineTarget =
                    hasBaselineStorage ? &clipmapState.baselineFluidCells[coordinate.storageIndex] : nullptr;
                const EvaluatedColumnContextSample sampled = sampleColumnContextClipmapCell(
                    static_cast<double>(coordinate.cellX) * ring.cellSpacingMeters,
                    static_cast<double>(coordinate.cellZ) * ring.cellSpacingMeters, ring.cellSpacingMeters, explorer,
                    samplingRelief, planetRadiusMeters, hasValidPlanetary, stratigraphyState, hint, localTriangleCache,
                    clipmapState.cachedVoronoiStratigraphy, skipBandARecipeAndStratigraphy, baselineTarget,
                    useSeparateBaselineRelief ? activeLocalFlowOverlay : nullptr);
                EvaluatedClipmapCellScratch& entry = evaluated[index];
                entry.cell = sampled.cell;
                entry.upwardMarginMeters = sampled.upwardMarginMeters;
                entry.downwardMarginMeters = sampled.downwardMarginMeters;
                entry.skipRecipeAndStratigraphy = sampled.skipRecipeAndStratigraphy;
                entry.cachedStratigraphyColumnIndex = sampled.cachedStratigraphyColumnIndex;
                entry.fallbackStratigraphyIndex = -1;
                if (!sampled.skipRecipeAndStratigraphy) {
                    entry.packedRecipe = packGpuGeologicalStackRecipe(sampled.recipe);
                    entry.recipeHash = hashPackedGpuRecordBytes(entry.packedRecipe);
                    if (sampled.cachedStratigraphyColumnIndex < 0) {
                        fallbackRecords[index] = packGpuColumnStratigraphyRecord(sampled.horizons);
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
        for (std::size_t index = 0U; index < dirtyCoordinates.size(); ++index) {
            if (dirtyCoordinates[index].fluidOnlyPatch) {
                continue;
            }
            const std::uint32_t storageSlot = dirtyCoordinates[index].storageIndex;
            const EvaluatedClipmapCellScratch& entry = evaluated[index];
            std::uint32_t recipeIndex = 0U;
            std::uint32_t stratigraphyIndex = 0U;
            if (!entry.skipRecipeAndStratigraphy) {
                recipeIndex = internPackedGpuRecord(clipmapState.gpuRecipes, clipmapState.recipeInternTable,
                                                    clipmapState.recipeEpochWriteCursor, recipeEpochEndLimit,
                                                    entry.packedRecipe, entry.recipeHash, tablesChangedOut) &
                              0x3FFU;
                if (entry.cachedStratigraphyColumnIndex >= 0) {
                    const auto columnIndex = static_cast<std::size_t>(entry.cachedStratigraphyColumnIndex);
                    std::uint32_t& cachedSlotIndex = clipmapState.cachedColumnInternedStratigraphyIndex[columnIndex];
                    if (cachedSlotIndex == sparseSdfInternInvalidSlotIndex) {
                        const auto& cachedEntry = clipmapState.cachedVoronoiStratigraphy[columnIndex];
                        cachedSlotIndex = internPackedGpuRecord(
                            clipmapState.gpuStratigraphyRecords, clipmapState.stratigraphyInternTable,
                            clipmapState.stratigraphyEpochWriteCursor, stratigraphyEpochEndLimit,
                            cachedEntry.packedRecord, cachedEntry.packedHash, tablesChangedOut);
                    }
                    stratigraphyIndex = cachedSlotIndex & 0x3FFU;
                } else if (entry.fallbackStratigraphyIndex >= 0) {
                    const auto fallbackSlot = static_cast<std::size_t>(entry.fallbackStratigraphyIndex);
                    stratigraphyIndex =
                        internPackedGpuRecord(clipmapState.gpuStratigraphyRecords, clipmapState.stratigraphyInternTable,
                                              clipmapState.stratigraphyEpochWriteCursor, stratigraphyEpochEndLimit,
                                              fallbackRecords[fallbackSlot], fallbackHashes[fallbackSlot],
                                              tablesChangedOut) &
                        0x3FFU;
                }
            }
            GpuColumnContextCell cell = entry.cell;
            const std::uint32_t existingUpperBits = cell.packedMetadata & 0xFFF00000U;
            cell.packedMetadata = existingUpperBits | recipeIndex | (stratigraphyIndex << 10U);
            clipmapState.cpuCells[storageSlot] = cell;
            clipmapState.cpuUpwardMarginsMeters[storageSlot] = entry.upwardMarginMeters;
            clipmapState.cpuDownwardMarginsMeters[storageSlot] = entry.downwardMarginMeters;
        }

        refineColumnContextRingSlopes(clipmapState, ring, targetOriginX, targetOriginZ,
                                      clipmapState.scratchSlopeRowColumnMasks, clipmapState.scratchDirtyRowColumnMasks);
    }

    // Refresh per-ring fluid & high-emission counters from this updated ring.
    std::uint32_t translucentCount = 0U;
    std::uint32_t opaqueCount = 0U;
    std::uint32_t emissionCount = 0U;
    const std::uint32_t ringEnd = ring.bufferBaseCellOffset + side * side;
    for (std::uint32_t slot = ring.bufferBaseCellOffset; slot < ringEnd; ++slot) {
        const std::uint32_t flags = (clipmapState.cpuCells[slot].packedMetadata >> 24U) & 0xFFU;
        if ((flags & sparseSdfColumnFlagHasActiveFluidSurface) != 0U) {
            if ((flags & sparseSdfColumnFlagIsOpaqueFluid) != 0U) {
                ++opaqueCount;
            } else {
                ++translucentCount;
            }
        }
        if ((flags & sparseSdfColumnFlagHasHighEmission) != 0U) {
            ++emissionCount;
        }
    }
    clipmapState.ringTranslucentFluidCellCounts[ringIndex] = translucentCount;
    clipmapState.ringOpaqueFluidCellCounts[ringIndex] = opaqueCount;
    clipmapState.ringHighEmissionCellCounts[ringIndex] = emissionCount;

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

[[nodiscard]] bool tryShiftPreservedClipmapRingOrigins(ColumnContextClipmapState& clipmapState,
                                                       std::uint32_t minimumActiveRing,
                                                       const PreviousChartFrameBasis& previousBasis,
                                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                       double planetRadiusMeters) noexcept {
    const double safeRadius = std::max(planetRadiusMeters, 1.0);
    std::array<glm::vec2, sparseSdfClipmapRingCount> shiftedOrigins{};
    for (std::uint32_t ringIndex = minimumActiveRing; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        const ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
        const double spacing = static_cast<double>(ring.cellSpacingMeters);
        const double halfSpan = 0.5 * static_cast<double>(ring.gridSide) * spacing;
        const double oldOriginEast = ring.hasPreservedOriginChartMeters
                                         ? static_cast<double>(ring.preservedOriginEastMeters)
                                         : (static_cast<double>(ring.originCellX) * spacing);
        const double oldOriginSouth = ring.hasPreservedOriginChartMeters
                                          ? static_cast<double>(ring.preservedOriginSouthMeters)
                                          : (static_cast<double>(ring.originCellZ) * spacing);
        const double oldCenterEast = oldOriginEast + halfSpan;
        const double oldCenterSouth = oldOriginSouth + halfSpan;
        const glm::dvec3 centerWorldDirection =
            glm::normalize(previousBasis.upAxis + (oldCenterEast / safeRadius) * previousBasis.eastAxis +
                           (oldCenterSouth / safeRadius) * previousBasis.southAxis);
        const double newUpDot = glm::dot(centerWorldDirection, explorer.up);
        if (newUpDot <= 0.5) {
            return false;
        }
        const double newCenterEast = (safeRadius / newUpDot) * glm::dot(centerWorldDirection, explorer.east);
        const double newCenterSouth = (safeRadius / newUpDot) * glm::dot(centerWorldDirection, explorer.south);
        shiftedOrigins[ringIndex] = glm::vec2{
            static_cast<float>(newCenterEast - halfSpan),
            static_cast<float>(newCenterSouth - halfSpan),
        };
    }
    for (std::uint32_t ringIndex = minimumActiveRing; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
        ring.preservedOriginEastMeters = shiftedOrigins[ringIndex].x;
        ring.preservedOriginSouthMeters = shiftedOrigins[ringIndex].y;
        ring.hasPreservedOriginChartMeters = true;
    }
    return true;
}

void reprojectPreservedClipmapRing(ColumnContextClipmapState& clipmapState, std::uint32_t ringIndex,
                                   std::int32_t targetOriginX, std::int32_t targetOriginZ,
                                   const PreviousChartFrameBasis& previousBasis,
                                   const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
                                   std::vector<GpuColumnContextCell>& previousRingSnapshot,
                                   std::vector<DirtyClipmapBufferSpan>& dirtySpansOut) {
    ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
    const std::uint32_t side = ring.gridSide;
    const std::uint32_t mask = side - 1U;
    const std::uint32_t ringCellCount = side * side;
    const std::uint32_t ringBase = ring.bufferBaseCellOffset;
    previousRingSnapshot.assign(clipmapState.cpuCells.begin() + static_cast<std::ptrdiff_t>(ringBase),
                                clipmapState.cpuCells.begin() + static_cast<std::ptrdiff_t>(ringBase) +
                                    static_cast<std::ptrdiff_t>(ringCellCount));

    const std::int32_t previousOriginX = ring.originCellX;
    const std::int32_t previousOriginZ = ring.originCellZ;
    const double spacing = static_cast<double>(ring.cellSpacingMeters);
    const double previousOriginEast = ring.hasPreservedOriginChartMeters
                                          ? static_cast<double>(ring.preservedOriginEastMeters)
                                          : (static_cast<double>(previousOriginX) * spacing);
    const double previousOriginSouth = ring.hasPreservedOriginChartMeters
                                           ? static_cast<double>(ring.preservedOriginSouthMeters)
                                           : (static_cast<double>(previousOriginZ) * spacing);
    const double safeRadius = std::max(planetRadiusMeters, 1.0);
    const double inverseRadius = 1.0 / safeRadius;

    const double upDotPreviousUp = glm::dot(explorer.up, previousBasis.upAxis);
    const double eastDotPreviousUp = glm::dot(explorer.east, previousBasis.upAxis);
    const double southDotPreviousUp = glm::dot(explorer.south, previousBasis.upAxis);
    const double upDotPreviousEast = glm::dot(explorer.up, previousBasis.eastAxis);
    const double eastDotPreviousEast = glm::dot(explorer.east, previousBasis.eastAxis);
    const double southDotPreviousEast = glm::dot(explorer.south, previousBasis.eastAxis);
    const double upDotPreviousSouth = glm::dot(explorer.up, previousBasis.southAxis);
    const double eastDotPreviousSouth = glm::dot(explorer.east, previousBasis.southAxis);
    const double southDotPreviousSouth = glm::dot(explorer.south, previousBasis.southAxis);

    const auto rotateEastToNewEast = static_cast<float>(eastDotPreviousEast);
    const auto rotateSouthToNewEast = static_cast<float>(eastDotPreviousSouth);
    const auto rotateEastToNewSouth = static_cast<float>(southDotPreviousEast);
    const auto rotateSouthToNewSouth = static_cast<float>(southDotPreviousSouth);
    const auto maximumLocalIndex = static_cast<std::int32_t>(side - 1U);

    for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
        const std::int32_t newCellZ = targetOriginZ + static_cast<std::int32_t>(localZ);
        const std::uint32_t newWrapZ = static_cast<std::uint32_t>(newCellZ) & mask;
        const double newSouthNormalized = (static_cast<double>(newCellZ) * spacing) * inverseRadius;
        const double rowPreviousUp = upDotPreviousUp + newSouthNormalized * southDotPreviousUp;
        const double rowPreviousEast = upDotPreviousEast + newSouthNormalized * southDotPreviousEast;
        const double rowPreviousSouth = upDotPreviousSouth + newSouthNormalized * southDotPreviousSouth;
        const std::uint32_t destinationRowBase = ringBase + newWrapZ * side;

        for (std::uint32_t localX = 0U; localX < side; ++localX) {
            const std::int32_t newCellX = targetOriginX + static_cast<std::int32_t>(localX);
            const std::uint32_t newWrapX = static_cast<std::uint32_t>(newCellX) & mask;
            const double newEastNormalized = (static_cast<double>(newCellX) * spacing) * inverseRadius;
            const double projectedPreviousUp = std::max(rowPreviousUp + newEastNormalized * eastDotPreviousUp, 0.1);
            const double projectedPreviousEast =
                safeRadius * (rowPreviousEast + newEastNormalized * eastDotPreviousEast) / projectedPreviousUp;
            const double projectedPreviousSouth =
                safeRadius * (rowPreviousSouth + newEastNormalized * eastDotPreviousSouth) / projectedPreviousUp;

            const auto sourceLocalX = std::clamp<std::int32_t>(
                static_cast<std::int32_t>(std::floor((projectedPreviousEast - previousOriginEast) / spacing + 0.5)), 0,
                maximumLocalIndex);
            const auto sourceLocalZ = std::clamp<std::int32_t>(
                static_cast<std::int32_t>(std::floor((projectedPreviousSouth - previousOriginSouth) / spacing + 0.5)),
                0, maximumLocalIndex);
            const std::uint32_t sourceWrapX = static_cast<std::uint32_t>(previousOriginX + sourceLocalX) & mask;
            const std::uint32_t sourceWrapZ = static_cast<std::uint32_t>(previousOriginZ + sourceLocalZ) & mask;

            GpuColumnContextCell copiedCell = previousRingSnapshot[sourceWrapZ * side + sourceWrapX];
            const float strikeEast = copiedCell.axesChartVectors.x;
            const float strikeSouth = copiedCell.axesChartVectors.y;
            const float windEast = copiedCell.axesChartVectors.z;
            const float windSouth = copiedCell.axesChartVectors.w;
            copiedCell.axesChartVectors = {
                strikeEast * rotateEastToNewEast + strikeSouth * rotateSouthToNewEast,
                strikeEast * rotateEastToNewSouth + strikeSouth * rotateSouthToNewSouth,
                windEast * rotateEastToNewEast + windSouth * rotateSouthToNewEast,
                windEast * rotateEastToNewSouth + windSouth * rotateSouthToNewSouth,
            };
            const float flowEast = copiedCell.fluidWaveAndFlow.z;
            const float flowSouth = copiedCell.fluidWaveAndFlow.w;
            copiedCell.fluidWaveAndFlow.z = flowEast * rotateEastToNewEast + flowSouth * rotateSouthToNewEast;
            copiedCell.fluidWaveAndFlow.w = flowEast * rotateEastToNewSouth + flowSouth * rotateSouthToNewSouth;
            clipmapState.cpuCells[destinationRowBase + newWrapX] = copiedCell;
        }
    }

    ring.originCellX = targetOriginX;
    ring.originCellZ = targetOriginZ;
    ring.preservedOriginEastMeters = 0.0f;
    ring.preservedOriginSouthMeters = 0.0f;
    ring.hasPreservedOriginChartMeters = false;
    ring.initialized = true;
    dirtySpansOut.push_back(DirtyClipmapBufferSpan{
        .firstCellIndex = ringBase,
        .cellCount = ringCellCount,
    });
    clipmapState.lastDirtyCellCount += ringCellCount;
    const std::uint32_t ringBit = 1U << ringIndex;
    clipmapState.lastDirtyRingMask |= ringBit;
}

} // namespace

void resetColumnContextClipmap(ColumnContextClipmapState& clipmapState) {
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        clipmapState.rings[ringIndex] = ToroidalClipmapRingState{
            .gridSide = sparseSdfClipmapRingSide,
            .bufferBaseCellOffset = ringIndex * sparseSdfClipmapCellsPerRing,
            .cellSpacingMeters = sparseSdfClipmapRingCellSpacingsMeters[ringIndex],
            .originCellX = 0,
            .originCellZ = 0,
            .preservedOriginEastMeters = 0.0f,
            .preservedOriginSouthMeters = 0.0f,
            .hasPreservedOriginChartMeters = false,
            .initialized = false,
        };
    }
    clipmapState.ringTranslucentFluidCellCounts.fill(0U);
    clipmapState.ringOpaqueFluidCellCounts.fill(0U);
    clipmapState.ringHighEmissionCellCounts.fill(0U);
    clipmapState.cpuCells.resize(sparseSdfClipmapTotalCellCount);
    clipmapState.cpuUpwardMarginsMeters.assign(sparseSdfClipmapTotalCellCount, 2.0f);
    clipmapState.cpuDownwardMarginsMeters.assign(sparseSdfClipmapTotalCellCount, 2.0f);
    clipmapState.baselineFluidCells.assign(sparseSdfLocalFlowBaselineCellCount, BaselineColumnFluidState{});
    clipmapState.gpuRecipes.clear();
    clipmapState.recipeInternTable.fill(OpenAddressedInternSlot{});
    clipmapState.gpuStratigraphyRecords.clear();
    clipmapState.stratigraphyInternTable.fill(OpenAddressedInternSlot{});
    std::fill(clipmapState.cachedColumnInternedStratigraphyIndex.begin(),
              clipmapState.cachedColumnInternedStratigraphyIndex.end(), sparseSdfInternInvalidSlotIndex);
    clipmapState.liveModificationDeltas.clear();

    const GpuGeologicalStackRecipe defaultGpuRecipe =
        packGpuGeologicalStackRecipe(engine::terrainArchetypes::GeologicalStackRecipe{});
    clipmapState.gpuRecipes.push_back(defaultGpuRecipe);
    seedDefaultInternHashSlot(clipmapState.recipeInternTable, defaultGpuRecipe);
    const GpuColumnStratigraphyRecord defaultGpuStratigraphy =
        packGpuColumnStratigraphyRecord(engine::terrainArchetypes::SharedColumnHorizonProfile{});
    clipmapState.gpuStratigraphyRecords.push_back(defaultGpuStratigraphy);
    seedDefaultInternHashSlot(clipmapState.stratigraphyInternTable, defaultGpuStratigraphy);
    clipmapState.activeTableEpoch = 0U;
    clipmapState.recipeEpochWriteCursor = 1U;
    clipmapState.stratigraphyEpochWriteCursor = 1U;

    clipmapState.previousLocalFlowBounds = {};
    clipmapState.pendingFullRebuildRingMask = 0U;
    clipmapState.minimumValidRingIndex = 0U;
    clipmapState.maximumValidRingCount = sparseSdfClipmapRingCount;
    clipmapState.lastDirtyCellCount = 0U;
    clipmapState.lastDirtyRingMask = 0U;
    clipmapState.lastScrolledRingMask = 0U;
    clipmapState.lastMutatedSolidRingMask = 0U;
    clipmapState.lastDirtyFluidRingMask = 0U;
    clipmapState.hasAnyTranslucentFluidCells = false;
    clipmapState.hasAnyOpaqueFluidCells = false;
    clipmapState.hasAnyHighEmissionCells = false;
    clipmapState.initialized = true;
}

void updateColumnContextClipmapForObserver(ColumnContextClipmapState& clipmapState,
                                           const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                           const engine::surfaceExplorer::SurfaceRelief& relief,
                                           double planetRadiusMeters, core::WorkQueue* workQueue, bool forceFullRefresh,
                                           std::vector<DirtyClipmapBufferSpan>& dirtySpansOut, bool& tablesChangedOut,
                                           bool& liveDeltasChangedOut, bool localFlowPatchChanged,
                                           bool allowProgressiveStreaming, bool isSamePlanetChartReanchor,
                                           const PreviousChartFrameBasis& previousChartBasis) {
    dirtySpansOut.clear();
    tablesChangedOut = liveDeltasChangedOut = false;
    clipmapState.lastDirtyCellCount = 0U;
    clipmapState.lastDirtyRingMask = 0U;
    clipmapState.lastScrolledRingMask = 0U;
    clipmapState.lastMutatedSolidRingMask = 0U;
    clipmapState.lastDirtyFluidRingMask = 0U;

    const bool hasValidPlanetary =
        relief.planetaryCells && engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells);
    const auto* stratigraphyState = (hasValidPlanetary && relief.planetaryCells->processFields.sourceColumns)
                                        ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
                                        : nullptr;
    ensureCachedVoronoiColumnStratigraphy(clipmapState, relief, stratigraphyState, hasValidPlanetary);

    // Altitude-gated fine-ring freezing during progressive interactive flight (avoids wasting 0.5 m / 3 m updates at
    // 300 m .. 3 km AGL while preserving all 7 rings for cold teleports, showcases, and ground exploration).
    std::uint32_t minimumActiveRing = 0U;
    if (allowProgressiveStreaming) {
        if (explorer.altitudeMeters > altitudeFreezeRingOneMeters) {
            minimumActiveRing = 2U;
        } else if (explorer.altitudeMeters > altitudeFreezeRingZeroMeters) {
            minimumActiveRing = 1U;
        }
    }

    const auto computeRingOrigin = [&](const ToroidalClipmapRingState& ring) noexcept {
        const auto halfSide = static_cast<std::int32_t>(ring.gridSide / 2U);
        const auto centerCellX = static_cast<std::int32_t>(std::floor(explorer.chartMeters.x / ring.cellSpacingMeters));
        const auto centerCellZ = static_cast<std::int32_t>(std::floor(explorer.chartMeters.y / ring.cellSpacingMeters));
        return std::pair<std::int32_t, std::int32_t>{centerCellX - halfSide, centerCellZ - halfSide};
    };

    const bool performedReset = forceFullRefresh || !clipmapState.initialized;
    bool preservedStaggeredReanchor = false;
    if (performedReset) {
        bool allActiveRingsInitialized =
            clipmapState.initialized && clipmapState.cpuCells.size() >= sparseSdfClipmapTotalCellCount;
        for (std::uint32_t ringIndex = minimumActiveRing;
             allActiveRingsInitialized && ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
            allActiveRingsInitialized = clipmapState.rings[ringIndex].initialized;
        }
        const bool canPreserveOnReanchor = allowProgressiveStreaming && isSamePlanetChartReanchor &&
                                           allActiveRingsInitialized && previousChartBasis.valid &&
                                           glm::dot(previousChartBasis.upAxis, explorer.up) > 0.99;

        if (canPreserveOnReanchor) {
            const bool basisTranslationOnly = glm::dot(previousChartBasis.eastAxis, explorer.east) > 0.995 &&
                                              glm::dot(previousChartBasis.southAxis, explorer.south) > 0.995;
            if (basisTranslationOnly &&
                tryShiftPreservedClipmapRingOrigins(clipmapState, minimumActiveRing, previousChartBasis, explorer,
                                                    planetRadiusMeters)) {
                preservedStaggeredReanchor = true;
            } else if (!basisTranslationOnly) {
                // Polar panel crossing rotated (east, south): fast CPU nearest-reproject keeps all outer rings live
                // out to 1,048 km with zero horizon/ocean collapse until each staggered rebuild slot runs!
                std::vector<GpuColumnContextCell> previousRingSnapshot;
                previousRingSnapshot.reserve(sparseSdfClipmapCellsPerRing);
                for (std::uint32_t ringIndex = minimumActiveRing + 1U; ringIndex < sparseSdfClipmapRingCount;
                     ++ringIndex) {
                    const auto [targetOriginX, targetOriginZ] = computeRingOrigin(clipmapState.rings[ringIndex]);
                    reprojectPreservedClipmapRing(clipmapState, ringIndex, targetOriginX, targetOriginZ,
                                                  previousChartBasis, explorer, planetRadiusMeters,
                                                  previousRingSnapshot, dirtySpansOut);
                }
                preservedStaggeredReanchor = true;
            }
        }

        if (preservedStaggeredReanchor) {
            if (clipmapState.pendingFullRebuildRingMask == 0U) {
                flipInternTablesForPreservedReanchorEpoch(clipmapState);
            }
            clipmapState.previousLocalFlowBounds = {};
            clipmapState.pendingFullRebuildRingMask =
                ((1U << sparseSdfClipmapRingCount) - 1U) & ~((1U << minimumActiveRing) - 1U);
        } else {
            resetColumnContextClipmap(clipmapState);
            tablesChangedOut = true;
        }
    }

    for (std::uint32_t frozenRing = 0U; frozenRing < minimumActiveRing; ++frozenRing) {
        clipmapState.rings[frozenRing].initialized = false;
        clipmapState.rings[frozenRing].hasPreservedOriginChartMeters = false;
        clipmapState.pendingFullRebuildRingMask &= ~(1U << frozenRing);
    }

    const ClipmapDirtyChartRectangle currentLocalFlowBounds =
        computeLocalFlowDirtyChartRectangle(explorer, relief, planetRadiusMeters);
    std::array<ClipmapDirtyChartRectangle, 2U> dirtyRectangles{};
    if (!performedReset && localFlowPatchChanged) {
        dirtyRectangles[0U] = clipmapState.previousLocalFlowBounds;
        dirtyRectangles[1U] = currentLocalFlowBounds;
    }
    clipmapState.previousLocalFlowBounds = currentLocalFlowBounds;

    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeLocalFlowOverlay =
        (relief.localFlow && engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow))
            ? relief.localFlow.get()
            : nullptr;
    engine::surfaceExplorer::SurfaceRelief reliefWithoutLocalFlow = relief;
    reliefWithoutLocalFlow.localFlow = nullptr;

    // On staggered same-planet chart re-anchor: outer rings stay preserved at valid shifted/reprojected origins out to
    // 1,048 km (zero horizon/ocean collapse on Frame 0), while rebuilding strictly 1 ring per frame from finest active
    // ring outward [0, 1, 2, 3, 4, 5, 6] so Band A and near-field terrain converge first while maxFrame stays <= 45 ms.
    constexpr std::array<std::uint32_t, sparseSdfClipmapRingCount> staggeredReanchorRingOrder{
        0U, 1U, 2U, 3U, 4U, 5U, 6U,
    };
    std::uint32_t selectedPendingRingThisFrame = sparseSdfClipmapRingCount;
    if (allowProgressiveStreaming && clipmapState.pendingFullRebuildRingMask != 0U) {
        for (const std::uint32_t candidateRing : staggeredReanchorRingOrder) {
            if (candidateRing >= minimumActiveRing &&
                (clipmapState.pendingFullRebuildRingMask & (1U << candidateRing)) != 0U) {
                selectedPendingRingThisFrame = candidateRing;
                break;
            }
        }
    }

    for (std::uint32_t ringIndex = minimumActiveRing; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        const std::uint32_t ringBit = 1U << ringIndex;
        const bool ringPendingFullRebuild = (clipmapState.pendingFullRebuildRingMask & ringBit) != 0U;
        if (allowProgressiveStreaming && ringPendingFullRebuild && ringIndex != selectedPendingRingThisFrame) {
            continue;
        }
        const bool ringWasUninitialized = !clipmapState.rings[ringIndex].initialized;
        const bool ringForcedRebuild =
            (performedReset && !preservedStaggeredReanchor) || ringPendingFullRebuild || ringWasUninitialized;
        const auto [targetOriginX, targetOriginZ] = computeRingOrigin(clipmapState.rings[ringIndex]);
        evaluateRingDirtyCells(clipmapState, ringIndex, targetOriginX, targetOriginZ, ringForcedRebuild,
                               ringWasUninitialized, dirtyRectangles, explorer, relief, reliefWithoutLocalFlow,
                               activeLocalFlowOverlay, planetRadiusMeters, workQueue, dirtySpansOut, tablesChangedOut);
        if (ringPendingFullRebuild) {
            clipmapState.pendingFullRebuildRingMask &= ~ringBit;
        }
    }

    std::uint32_t effectiveMinimumValidRing = minimumActiveRing;
    while (effectiveMinimumValidRing + 1U < sparseSdfClipmapRingCount &&
           !clipmapState.rings[effectiveMinimumValidRing].initialized) {
        ++effectiveMinimumValidRing;
    }
    std::uint32_t contiguousValidRingCount = effectiveMinimumValidRing;
    for (std::uint32_t ringIndex = effectiveMinimumValidRing; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        if (!clipmapState.rings[ringIndex].initialized) {
            break;
        }
        contiguousValidRingCount = ringIndex + 1U;
    }
    clipmapState.minimumValidRingIndex = effectiveMinimumValidRing;
    clipmapState.maximumValidRingCount = std::max(contiguousValidRingCount, effectiveMinimumValidRing + 1U);

    std::uint32_t totalTranslucent = 0U;
    std::uint32_t totalOpaque = 0U;
    std::uint32_t totalEmission = 0U;
    for (std::uint32_t ringIndex = effectiveMinimumValidRing; ringIndex < clipmapState.maximumValidRingCount;
         ++ringIndex) {
        totalTranslucent += clipmapState.ringTranslucentFluidCellCounts[ringIndex];
        totalOpaque += clipmapState.ringOpaqueFluidCellCounts[ringIndex];
        totalEmission += clipmapState.ringHighEmissionCellCounts[ringIndex];
    }
    clipmapState.hasAnyTranslucentFluidCells = totalTranslucent > 0U;
    clipmapState.hasAnyOpaqueFluidCells = totalOpaque > 0U;
    clipmapState.hasAnyHighEmissionCells = totalEmission > 0U;
    liveDeltasChangedOut = false;
}

} // namespace derivean::render::sparseSdf
