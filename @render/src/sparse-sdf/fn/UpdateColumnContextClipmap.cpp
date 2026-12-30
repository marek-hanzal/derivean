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

void evaluateRingDirtyCells(ColumnContextClipmapState& clipmapState, ToroidalClipmapRingState& ring,
                            std::int32_t targetOriginX, std::int32_t targetOriginZ, bool fullRebuild,
                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                            const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                            core::WorkQueue* workQueue, std::vector<DirtyClipmapBufferSpan>& dirtySpansOut,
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
}

} // namespace

void resetColumnContextClipmap(ColumnContextClipmapState& clipmapState) {
    clipmapState.ring0 = {.gridSide = sparseSdfClipmapRing0Side,
                          .bufferBaseCellOffset = 0U,
                          .cellSpacingMeters = sparseSdfClipmapRing0CellSpacingMeters};
    clipmapState.ring1 = {.gridSide = sparseSdfClipmapRing1Side,
                          .bufferBaseCellOffset = sparseSdfClipmapRing0Side * sparseSdfClipmapRing0Side,
                          .cellSpacingMeters = sparseSdfClipmapRing1CellSpacingMeters};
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
    const auto [innerTargetOriginX, innerTargetOriginZ] = computeRingOrigin(clipmapState.ring0);
    const auto [outerTargetOriginX, outerTargetOriginZ] = computeRingOrigin(clipmapState.ring1);
    evaluateRingDirtyCells(clipmapState, clipmapState.ring0, innerTargetOriginX, innerTargetOriginZ,
                           forceFullRefresh || !clipmapState.ring0.initialized, explorer, relief, planetRadiusMeters,
                           workQueue, dirtySpansOut, tablesChangedOut);
    evaluateRingDirtyCells(clipmapState, clipmapState.ring1, outerTargetOriginX, outerTargetOriginZ,
                           forceFullRefresh || !clipmapState.ring1.initialized, explorer, relief, planetRadiusMeters,
                           workQueue, dirtySpansOut, tablesChangedOut);
    // 2.5D live bolide craters, seismic edits, and deposited voxels are already baked authoritatively into
    // solidBedElevationMeters and fallbackOptics by sampleWorldArchetypeContextFromPlanetaryReliefDirect;
    // liveModificationDeltas remains reserved for additive 3D-only subterranean/overhang live modifications.
    liveDeltasChangedOut = false;
}

} // namespace derivean::render::sparseSdf
