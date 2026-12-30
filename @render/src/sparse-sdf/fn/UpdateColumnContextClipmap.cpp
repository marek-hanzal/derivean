// Cohesive unified 7-ring toroidal ColumnContextClipmap updater (265 lines): computes dirty toroidal edge strips
// across Rings 0..6 (0.5 m .. 1,048 km), evaluates cells in parallel via WorkQueue, refines finite-difference slopes,
// and emits compact dirty byte spans for GPU upload.
#include "sparse-sdf/fn/UpdateColumnContextClipmap.hpp"

#include "planet-columns/schema/PlanetColumns.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/PackSparseSdfGpuSchemas.hpp"
#include "sparse-sdf/fn/RefineColumnContextClipmapSlope.hpp"
#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::render::sparseSdf {
namespace {

void evaluateRingDirtyCells(ColumnContextClipmapState& clipmapState, std::uint32_t ringIndex,
                            std::int32_t targetOriginX, std::int32_t targetOriginZ, bool fullRebuild,
                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                            const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                            core::WorkQueue* workQueue, std::vector<DirtyClipmapBufferSpan>& dirtySpansOut,
                            bool& tablesChangedOut, std::uint32_t& dirtyRingMaskInOut) {
    ToroidalClipmapRingState& ring = clipmapState.rings[ringIndex];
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
    std::vector<EvaluatedColumnContextSample> evaluated(dirtyCoordinates.size());
    const auto evaluateColumnTask = [&](std::size_t taskIndex) {
        thread_local engine::terrainArchetypes::DirectColumnTriangleCache localTriangleCache{};
        ++localTriangleCache.generation;
        std::uint32_t hint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        const auto& coordinate = dirtyCoordinates[taskIndex];
        evaluated[taskIndex] = sampleColumnContextClipmapCell(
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

    const auto internRecipe = [&](const engine::terrainArchetypes::GeologicalStackRecipe& recipe) {
        for (std::uint32_t existingIndex = 0U; existingIndex < clipmapState.cpuRecipes.size(); ++existingIndex) {
            if (clipmapState.cpuRecipes[existingIndex] == recipe) {
                return existingIndex;
            }
        }
        if (clipmapState.cpuRecipes.size() >= sparseSdfMaximumStackRecipes) {
            return 0U;
        }
        const auto newIndex = static_cast<std::uint32_t>(clipmapState.cpuRecipes.size());
        clipmapState.cpuRecipes.push_back(recipe);
        clipmapState.gpuRecipes.push_back(packGpuGeologicalStackRecipe(recipe));
        tablesChangedOut = true;
        return newIndex;
    };
    const auto internProfile = [&](const engine::terrainArchetypes::SharedColumnHorizonProfile& profile) {
        for (std::uint32_t existingIndex = 0U; existingIndex < clipmapState.cpuStratigraphyProfiles.size();
             ++existingIndex) {
            if (clipmapState.cpuStratigraphyProfiles[existingIndex] == profile) {
                return existingIndex;
            }
        }
        if (clipmapState.cpuStratigraphyProfiles.size() >= sparseSdfMaximumStratigraphyRecords) {
            return 0U;
        }
        const auto newIndex = static_cast<std::uint32_t>(clipmapState.cpuStratigraphyProfiles.size());
        clipmapState.cpuStratigraphyProfiles.push_back(profile);
        clipmapState.gpuStratigraphyRecords.push_back(packGpuColumnStratigraphyRecord(profile));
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
        clipmapState.cpuCells[storageSlot] = cell;
        clipmapState.cpuUpwardMarginsMeters[storageSlot] = evaluated[index].upwardMarginMeters;
        clipmapState.cpuDownwardMarginsMeters[storageSlot] = evaluated[index].downwardMarginMeters;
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
    clipmapState.cpuStratigraphyProfiles.clear();
    clipmapState.gpuStratigraphyRecords.clear();
    clipmapState.liveModificationDeltas.clear();
    clipmapState.cpuRecipes.push_back(engine::terrainArchetypes::GeologicalStackRecipe{});
    clipmapState.gpuRecipes.push_back(packGpuGeologicalStackRecipe(clipmapState.cpuRecipes.front()));
    clipmapState.cpuStratigraphyProfiles.push_back(engine::terrainArchetypes::SharedColumnHorizonProfile{});
    clipmapState.gpuStratigraphyRecords.push_back(
        packGpuColumnStratigraphyRecord(clipmapState.cpuStratigraphyProfiles.front()));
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
                                           bool& liveDeltasChangedOut) {
    dirtySpansOut.clear();
    tablesChangedOut = liveDeltasChangedOut = false;
    clipmapState.lastDirtyCellCount = 0U;
    clipmapState.lastDirtyRingMask = 0U;
    if (forceFullRefresh || !clipmapState.initialized) {
        resetColumnContextClipmap(clipmapState);
        tablesChangedOut = true;
    }
    const auto computeRingOrigin = [&](const ToroidalClipmapRingState& ring) noexcept {
        const auto halfSide = static_cast<std::int32_t>(ring.gridSide / 2U);
        const auto centerCellX = static_cast<std::int32_t>(std::floor(explorer.chartMeters.x / ring.cellSpacingMeters));
        const auto centerCellZ = static_cast<std::int32_t>(std::floor(explorer.chartMeters.y / ring.cellSpacingMeters));
        return std::pair<std::int32_t, std::int32_t>{centerCellX - halfSide, centerCellZ - halfSide};
    };

    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        const auto [targetOriginX, targetOriginZ] = computeRingOrigin(clipmapState.rings[ringIndex]);
        evaluateRingDirtyCells(clipmapState, ringIndex, targetOriginX, targetOriginZ,
                               forceFullRefresh || !clipmapState.rings[ringIndex].initialized, explorer, relief,
                               planetRadiusMeters, workQueue, dirtySpansOut, tablesChangedOut,
                               clipmapState.lastDirtyRingMask);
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
