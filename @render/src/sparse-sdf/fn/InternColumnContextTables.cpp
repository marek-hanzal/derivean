#include "sparse-sdf/fn/InternColumnContextTables.hpp"

#include "sparse-sdf/fn/PackSparseSdfGpuSchemas.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::render::sparseSdf::detail {
namespace {

constexpr std::uint32_t minimumAuthoritativeStratigraphyUnits = 3U;

} // namespace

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

} // namespace derivean::render::sparseSdf::detail
