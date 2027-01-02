#include "sparse-sdf/fn/InternColumnContextTables.hpp"

#include "sparse-sdf/fn/PackSparseSdfGpuSchemas.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::terrain::sparseSdf::detail {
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
    if (!hasValidPlanetary || !relief.planetaryCells || !relief.planetaryCells->grid ||
        relief.planetaryCells->grid->cellDirections.empty()) {
        clipmapState.cachedVoronoiStratigraphyHot.clear();
        clipmapState.cachedVoronoiStratigraphyCold.clear();
        clipmapState.cachedColumnInternedStratigraphyIndex.clear();
        clipmapState.cachedStratigraphyPlanetSeed = 0U;
        clipmapState.cachedStratigraphyBaseRevision = 0U;
        clipmapState.cachedStratigraphyStatePointer = nullptr;
        clipmapState.cachedStratigraphyPlanetaryCellsPointer = nullptr;
        return;
    }
    const std::size_t columnCount = relief.planetaryCells->grid->cellDirections.size();
    const std::uint64_t planetSeed = relief.planetaryCells->planetSeed;
    const void* planetaryCellsPointer = static_cast<const void*>(relief.planetaryCells.get());
    if (clipmapState.cachedStratigraphyPlanetSeed == planetSeed &&
        clipmapState.cachedStratigraphyBaseRevision == relief.baseRevision &&
        clipmapState.cachedStratigraphyStatePointer == static_cast<const void*>(stratigraphyState) &&
        clipmapState.cachedStratigraphyPlanetaryCellsPointer == planetaryCellsPointer &&
        clipmapState.cachedVoronoiStratigraphyHot.size() == columnCount &&
        clipmapState.cachedVoronoiStratigraphyCold.size() == columnCount) {
        return;
    }

    clipmapState.cachedVoronoiStratigraphyHot.assign(columnCount, CachedVoronoiColumnStratigraphyHot{});
    clipmapState.cachedVoronoiStratigraphyCold.assign(columnCount, CachedVoronoiColumnStratigraphyCold{});
    clipmapState.cachedColumnInternedStratigraphyIndex.assign(columnCount, sparseSdfInternInvalidSlotIndex);
    if (stratigraphyState != nullptr && !stratigraphyState->activeUnitCount.empty()) {
        const std::size_t authoritativeColumnCount = std::min(columnCount, stratigraphyState->activeUnitCount.size());
        for (std::uint32_t columnIndex = 0U; columnIndex < authoritativeColumnCount; ++columnIndex) {
            if (stratigraphyState->activeUnitCount[columnIndex] < minimumAuthoritativeStratigraphyUnits) {
                continue;
            }
            engine::terrainArchetypes::WorldArchetypeContext columnKeyContext{};
            columnKeyContext.columnIndex = columnIndex;
            CachedVoronoiColumnStratigraphyHot& hotEntry = clipmapState.cachedVoronoiStratigraphyHot[columnIndex];
            hotEntry.horizons =
                engine::terrainArchetypes::prepareColumnHorizonProfile(columnKeyContext, stratigraphyState);
            if (hotEntry.horizons.horizonCount > 0U) {
                CachedVoronoiColumnStratigraphyCold& coldEntry =
                    clipmapState.cachedVoronoiStratigraphyCold[columnIndex];
                coldEntry.packedRecord = packGpuColumnStratigraphyRecord(hotEntry.horizons);
                coldEntry.packedHash = hashPackedGpuRecordBytes(coldEntry.packedRecord);
                hotEntry.valid = true;
            }
        }
    }
    clipmapState.cachedStratigraphyPlanetSeed = planetSeed;
    clipmapState.cachedStratigraphyBaseRevision = relief.baseRevision;
    clipmapState.cachedStratigraphyStatePointer = static_cast<const void*>(stratigraphyState);
    clipmapState.cachedStratigraphyPlanetaryCellsPointer = planetaryCellsPointer;
}

void ensureFallbackVoronoiColumnStratigraphy(
    ColumnContextClipmapState& clipmapState, std::size_t columnIndex,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState) {
    if (columnIndex >= clipmapState.cachedVoronoiStratigraphyHot.size() ||
        columnIndex >= clipmapState.cachedVoronoiStratigraphyCold.size()) {
        return;
    }
    CachedVoronoiColumnStratigraphyHot& hotEntry = clipmapState.cachedVoronoiStratigraphyHot[columnIndex];
    if (hotEntry.valid) {
        return;
    }
    if (relief.planetaryCells && relief.planetaryCells->grid &&
        columnIndex < relief.planetaryCells->grid->cellDirections.size()) {
        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
        const engine::terrainArchetypes::WorldArchetypeContext columnCenterContext =
            engine::terrainArchetypes::sampleWorldArchetypeContextFromPlanetaryReliefDirect(
                *relief.planetaryCells, relief.planetaryCells->grid->cellDirections[columnIndex], planetRadiusMeters,
                triangleHint, nullptr, nullptr, &relief);
        hotEntry.horizons =
            engine::terrainArchetypes::prepareColumnHorizonProfile(columnCenterContext, stratigraphyState);
    }
    CachedVoronoiColumnStratigraphyCold& coldEntry = clipmapState.cachedVoronoiStratigraphyCold[columnIndex];
    coldEntry.packedRecord = packGpuColumnStratigraphyRecord(hotEntry.horizons);
    coldEntry.packedHash = hashPackedGpuRecordBytes(coldEntry.packedRecord);
    hotEntry.valid = true;
}

} // namespace derivean::terrain::sparseSdf::detail
