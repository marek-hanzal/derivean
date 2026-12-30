// Cohesive unified 7-ring toroidal ColumnContextClipmap updater (378 lines): computes dirty toroidal edge strips
// and scoped local-flow dirty rectangles across Rings 0..6 (0.5 m .. 1,048 km), evaluates cells in 64-cell coherent
// WorkQueue batches, refines finite-difference slopes, and emits compact dirty byte spans for GPU upload.
#include "sparse-sdf/fn/UpdateColumnContextClipmap.hpp"

#include "planet-columns/schema/PlanetColumns.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/PackSparseSdfGpuSchemas.hpp"
#include "sparse-sdf/fn/RefineColumnContextClipmapSlope.hpp"
#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::render::sparseSdf {
namespace {

template <typename PackedGpuRecord>
[[nodiscard]] std::uint64_t hashPackedGpuRecordBytes(const PackedGpuRecord& record) noexcept {
    std::array<std::uint8_t, sizeof(PackedGpuRecord)> bytes{};
    std::memcpy(bytes.data(), &record, sizeof(PackedGpuRecord));
    std::uint64_t hash = 14695981039346656037ULL;
    for (const std::uint8_t byteValue : bytes) {
        hash ^= static_cast<std::uint64_t>(byteValue);
        hash *= 1099511628211ULL;
    }
    return hash;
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
    const double cellMargin = static_cast<double>(cellSpacingMeters);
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

void evaluateRingDirtyCells(ColumnContextClipmapState& clipmapState, std::uint32_t ringIndex,
                            std::int32_t targetOriginX, std::int32_t targetOriginZ, bool fullRebuild,
                            const std::array<ClipmapDirtyChartRectangle, 2U>& dirtyRectangles,
                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                            const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                            core::WorkQueue* workQueue, std::vector<DirtyClipmapBufferSpan>& dirtySpansOut,
                            bool& tablesChangedOut, std::uint32_t& dirtyRingMaskInOut) {
    ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
    const std::uint32_t side = ring.gridSide;
    const std::uint32_t mask = side - 1U;
    const std::int32_t deltaX = targetOriginX - ring.originCellX;
    const std::int32_t deltaZ = targetOriginZ - ring.originCellZ;
    const bool hasAnyDirtyRectangle = dirtyRectangles[0U].valid || dirtyRectangles[1U].valid;
    if (!fullRebuild && deltaX == 0 && deltaZ == 0 && !hasAnyDirtyRectangle) {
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
                                        : static_cast<std::size_t>(side) * (std::abs(deltaX) + std::abs(deltaZ) + 4U));
    std::vector<std::uint8_t> dirtyRows(side, 0U);
    for (std::uint32_t localZ = 0U; localZ < side; ++localZ) {
        const std::int32_t worldZ = targetOriginZ + static_cast<std::int32_t>(localZ);
        const bool rowOld =
            !rebuildAll && worldZ >= previousOriginZ && worldZ < previousOriginZ + static_cast<std::int32_t>(side);
        const std::uint32_t wrapZ = static_cast<std::uint32_t>(worldZ) & mask;
        for (std::uint32_t localX = 0U; localX < side; ++localX) {
            const std::int32_t worldX = targetOriginX + static_cast<std::int32_t>(localX);
            const bool insideOldRing =
                rowOld && worldX >= previousOriginX && worldX < previousOriginX + static_cast<std::int32_t>(side);
            if (insideOldRing &&
                (!hasAnyDirtyRectangle ||
                 !isCellInsideDirtyRectangles(worldX, worldZ, ring.cellSpacingMeters, dirtyRectangles))) {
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

    struct EvaluatedHashedSample {
        EvaluatedColumnContextSample sample{};
        GpuGeologicalStackRecipe packedRecipe{};
        GpuColumnStratigraphyRecord packedStratigraphy{};
        std::uint64_t recipeHash = 0U;
        std::uint64_t stratigraphyHash = 0U;
    };

    std::vector<EvaluatedHashedSample> evaluated(dirtyCoordinates.size());
    constexpr std::size_t cellsPerWorkerBatch = 64U;
    const std::size_t batchCount = (dirtyCoordinates.size() + cellsPerWorkerBatch - 1U) / cellsPerWorkerBatch;
    const auto evaluateColumnBatch = [&](std::size_t batchIndex) {
        thread_local engine::terrainArchetypes::DirectColumnTriangleCache localTriangleCache{};
        ++localTriangleCache.generation;
        std::uint32_t hint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        const std::size_t startIndex = batchIndex * cellsPerWorkerBatch;
        const std::size_t endIndex = std::min(startIndex + cellsPerWorkerBatch, dirtyCoordinates.size());
        for (std::size_t index = startIndex; index < endIndex; ++index) {
            const auto& coordinate = dirtyCoordinates[index];
            EvaluatedHashedSample& entry = evaluated[index];
            entry.sample = sampleColumnContextClipmapCell(
                static_cast<double>(coordinate.cellX) * ring.cellSpacingMeters,
                static_cast<double>(coordinate.cellZ) * ring.cellSpacingMeters, ring.cellSpacingMeters, explorer,
                relief, planetRadiusMeters, hasValidPlanetary, stratigraphyState, hint, localTriangleCache);
            entry.packedRecipe = packGpuGeologicalStackRecipe(entry.sample.recipe);
            entry.recipeHash = hashPackedGpuRecordBytes(entry.packedRecipe);
            entry.packedStratigraphy = packGpuColumnStratigraphyRecord(entry.sample.horizons);
            entry.stratigraphyHash = hashPackedGpuRecordBytes(entry.packedStratigraphy);
        }
    };
    if (workQueue != nullptr && batchCount >= 2U) {
        workQueue->runBatch(batchCount, evaluateColumnBatch);
    } else {
        for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
            evaluateColumnBatch(batchIndex);
        }
    }

    const auto internRecipe = [&](const EvaluatedHashedSample& entry) {
        if (const auto found = clipmapState.recipeHashToIndex.find(entry.recipeHash);
            found != clipmapState.recipeHashToIndex.end() &&
            clipmapState.cpuRecipes[found->second] == entry.sample.recipe) {
            return found->second;
        }
        for (std::uint32_t existingIndex = 0U; existingIndex < clipmapState.cpuRecipes.size(); ++existingIndex) {
            if (clipmapState.cpuRecipes[existingIndex] == entry.sample.recipe) {
                return existingIndex;
            }
        }
        if (clipmapState.cpuRecipes.size() >= sparseSdfMaximumStackRecipes) {
            return 0U;
        }
        const auto newIndex = static_cast<std::uint32_t>(clipmapState.cpuRecipes.size());
        clipmapState.cpuRecipes.push_back(entry.sample.recipe);
        clipmapState.gpuRecipes.push_back(entry.packedRecipe);
        clipmapState.recipeHashToIndex.try_emplace(entry.recipeHash, newIndex);
        tablesChangedOut = true;
        return newIndex;
    };
    const auto internProfile = [&](const EvaluatedHashedSample& entry) {
        if (const auto found = clipmapState.stratigraphyHashToIndex.find(entry.stratigraphyHash);
            found != clipmapState.stratigraphyHashToIndex.end() &&
            clipmapState.cpuStratigraphyProfiles[found->second] == entry.sample.horizons) {
            return found->second;
        }
        for (std::uint32_t existingIndex = 0U; existingIndex < clipmapState.cpuStratigraphyProfiles.size();
             ++existingIndex) {
            if (clipmapState.cpuStratigraphyProfiles[existingIndex] == entry.sample.horizons) {
                return existingIndex;
            }
        }
        if (clipmapState.cpuStratigraphyProfiles.size() >= sparseSdfMaximumStratigraphyRecords) {
            return 0U;
        }
        const auto newIndex = static_cast<std::uint32_t>(clipmapState.cpuStratigraphyProfiles.size());
        clipmapState.cpuStratigraphyProfiles.push_back(entry.sample.horizons);
        clipmapState.gpuStratigraphyRecords.push_back(entry.packedStratigraphy);
        clipmapState.stratigraphyHashToIndex.try_emplace(entry.stratigraphyHash, newIndex);
        tablesChangedOut = true;
        return newIndex;
    };

    for (std::size_t index = 0U; index < dirtyCoordinates.size(); ++index) {
        const std::uint32_t storageSlot = dirtyCoordinates[index].storageIndex;
        const std::uint32_t recipeIndex = internRecipe(evaluated[index]) & 0x3FFU;
        const std::uint32_t stratigraphyIndex = internProfile(evaluated[index]) & 0x3FFU;
        GpuColumnContextCell cell = evaluated[index].sample.cell;
        const std::uint32_t existingUpperBits = cell.packedMetadata & 0xFFF00000U;
        cell.packedMetadata = existingUpperBits | recipeIndex | (stratigraphyIndex << 10U);
        clipmapState.cpuCells[storageSlot] = cell;
        clipmapState.cpuUpwardMarginsMeters[storageSlot] = evaluated[index].sample.upwardMarginMeters;
        clipmapState.cpuDownwardMarginsMeters[storageSlot] = evaluated[index].sample.downwardMarginMeters;
    }

    refineColumnContextRingSlopes(clipmapState, ring, targetOriginX, targetOriginZ, dirtyRows);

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
    clipmapState.lastDirtyCellCount += static_cast<std::uint32_t>(dirtyCoordinates.size());
    dirtyRingMaskInOut |= (1U << ringIndex);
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
            .initialized = false,
        };
    }
    clipmapState.ringTranslucentFluidCellCounts.fill(0U);
    clipmapState.ringOpaqueFluidCellCounts.fill(0U);
    clipmapState.ringHighEmissionCellCounts.fill(0U);
    clipmapState.cpuCells.resize(sparseSdfClipmapTotalCellCount);
    clipmapState.cpuUpwardMarginsMeters.assign(sparseSdfClipmapTotalCellCount, 2.0f);
    clipmapState.cpuDownwardMarginsMeters.assign(sparseSdfClipmapTotalCellCount, 2.0f);
    clipmapState.cpuRecipes.clear();
    clipmapState.gpuRecipes.clear();
    clipmapState.recipeHashToIndex.clear();
    clipmapState.cpuStratigraphyProfiles.clear();
    clipmapState.gpuStratigraphyRecords.clear();
    clipmapState.stratigraphyHashToIndex.clear();
    clipmapState.liveModificationDeltas.clear();
    clipmapState.cpuRecipes.push_back(engine::terrainArchetypes::GeologicalStackRecipe{});
    const GpuGeologicalStackRecipe defaultGpuRecipe = packGpuGeologicalStackRecipe(clipmapState.cpuRecipes.front());
    clipmapState.gpuRecipes.push_back(defaultGpuRecipe);
    clipmapState.recipeHashToIndex.emplace(hashPackedGpuRecordBytes(defaultGpuRecipe), 0U);
    clipmapState.cpuStratigraphyProfiles.push_back(engine::terrainArchetypes::SharedColumnHorizonProfile{});
    const GpuColumnStratigraphyRecord defaultGpuStratigraphy =
        packGpuColumnStratigraphyRecord(clipmapState.cpuStratigraphyProfiles.front());
    clipmapState.gpuStratigraphyRecords.push_back(defaultGpuStratigraphy);
    clipmapState.stratigraphyHashToIndex.emplace(hashPackedGpuRecordBytes(defaultGpuStratigraphy), 0U);
    clipmapState.previousLocalFlowBounds = {};
    clipmapState.lastDirtyCellCount = 0U;
    clipmapState.lastDirtyRingMask = 0U;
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
                                           bool& liveDeltasChangedOut, bool localFlowPatchChanged) {
    dirtySpansOut.clear();
    tablesChangedOut = liveDeltasChangedOut = false;
    clipmapState.lastDirtyCellCount = 0U;
    clipmapState.lastDirtyRingMask = 0U;
    const bool performedReset = forceFullRefresh || !clipmapState.initialized;
    if (performedReset) {
        resetColumnContextClipmap(clipmapState);
        tablesChangedOut = true;
    }

    const ClipmapDirtyChartRectangle currentLocalFlowBounds =
        computeLocalFlowDirtyChartRectangle(explorer, relief, planetRadiusMeters);
    std::array<ClipmapDirtyChartRectangle, 2U> dirtyRectangles{};
    if (!performedReset && localFlowPatchChanged) {
        dirtyRectangles[0U] = clipmapState.previousLocalFlowBounds;
        dirtyRectangles[1U] = currentLocalFlowBounds;
    }
    clipmapState.previousLocalFlowBounds = currentLocalFlowBounds;

    const auto computeRingOrigin = [&](const ToroidalClipmapRingState& ring) noexcept {
        const auto halfSide = static_cast<std::int32_t>(ring.gridSide / 2U);
        const auto centerCellX = static_cast<std::int32_t>(std::floor(explorer.chartMeters.x / ring.cellSpacingMeters));
        const auto centerCellZ = static_cast<std::int32_t>(std::floor(explorer.chartMeters.y / ring.cellSpacingMeters));
        return std::pair<std::int32_t, std::int32_t>{centerCellX - halfSide, centerCellZ - halfSide};
    };

    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        const auto [targetOriginX, targetOriginZ] = computeRingOrigin(clipmapState.rings[ringIndex]);
        const bool ringForcedRebuild = forceFullRefresh || !clipmapState.rings[ringIndex].initialized;
        evaluateRingDirtyCells(clipmapState, ringIndex, targetOriginX, targetOriginZ, ringForcedRebuild,
                               dirtyRectangles, explorer, relief, planetRadiusMeters, workQueue, dirtySpansOut,
                               tablesChangedOut, clipmapState.lastDirtyRingMask);
    }

    std::uint32_t totalTranslucent = 0U;
    std::uint32_t totalOpaque = 0U;
    std::uint32_t totalEmission = 0U;
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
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
